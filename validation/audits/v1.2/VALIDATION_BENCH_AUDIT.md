# Independent validation bench audit

Date: 2026-10-10. Working tree: `/home/chsch95/ICARION-v1.2-sync`.
HEAD: `f53a824c27cc61cdf932884180847b048c886ab2`; existing uncommitted repairs are
part of the inspected source. This report does not approve a release.

## Executive summary

The static FieldSolver has substantial analytical and independent numerical
validation machinery. Parallel plates, coaxial and spherical capacitors test
potential and electric field. Nonzero Neumann data, signed floating charge,
superposition, mesh refinement, runtime FieldArrays and trajectory coupling have
explicit checks. Historical clean-source P2-B and FEM-supplement PASS evidence is
available for `1661e979`. It predates the current repairs and must not be promoted
to a successful validation of this working tree.

The immediate release risk is the evidence pipeline. The aggregator accepts test
logs by substring, does not uniformly require PASS for all mandatory physical
rows, and does not bind all imported results to the current executable hashes.
The release workflow does not run or consume the spherical/Elmer supplement.
These gaps should be resolved before the expensive final campaign.

Outside FieldSolver, the infrastructure mixes unit tests, process smoke runs,
scientific diagnostics and historical reports. Some analytical CTests are sound;
some named instrument tests only verify formulas. Several suite exit codes do
not include quantitative analysis. All 497 stored simulation configurations in
`validation/config{,s}/` violate the strict current schema, although three sampled
runtime dry runs accept compatibility forms. This requires a contract review,
not a conclusion that all historical physics was wrong.

The strongest SC evidence is the isolated Coulomb pair and restricted grounded-
electrode FEM reaction tests, not the old square-root cloud-expansion fit.
Diffusion is implemented as a diagnostic but lacks an acceptance gate. No broad
experimental or 100k-ion SC validation claim is supported by this audit.

## Method and limits

The audit inspected runner source, call chains, configurations, policy files,
unit-test assertions, workflow selections and retained evidence. An inventory
of files is in `diagnostics/inventory.json`; it includes generated tutorial data.
Configuration sweeps were reviewed through their generators, file inventory and
schema diagnostics rather than interpreting every generated configuration as a
separate scientific study. The audit did not rederive every element assembly or
recompute all historical HDF5 results. It is not a new production-code audit.

Executed during this audit:

- 251 FieldSolver Python tests: PASS in 33.94 s. Existing mocks and isolated
  negative controls ran; no full physical campaign was invoked.
- Eight CTests: PASS in 2.85 s: SpaceChargeHardening, ChargeDeposition,
  SpaceChargeDirectModel, RK4, RK45, Boris, boundary actions and Einzel tutorial.
- CTest discovery: 90 tests registered in the available Release CPU build.
- Strict schema inspection: 507 JSON files, of which 497 are simulation configs
  and ten are other JSON documents. All 497 simulation configs failed schema.
- Three legacy runtime dry runs: all accepted; see `diagnostics/dry_runs.json`.
- Seven FieldSolver runner `--help` calls, synthetic text/classifier probes and
  inspection of 34 retained historical summary/provenance documents.

The binaries were the existing `build-release-repair-20261006` binaries. No fresh
release build, full CTest sweep, expensive instrument sweep, Elmer campaign,
GPU campaign or physical release campaign was run here. The successful selected
tests demonstrate their limited behavior for those binaries; final build/source
binding remains a release precondition. All source files existing at diagnostic
snapshot time were hashed for a final no-change check.

## Evidence and status definitions

Evidence classes describe the reference, not the success of a run:

| Code | Meaning |
| --- | --- |
| A | Execution/output smoke check |
| B | Historical or implementation-specific regression |
| C | Analytical/theoretical reference evaluated independently of the tested result |
| D | Independent numerical implementation or discretization |
| E | Traceable comparison with measured experimental data |
| F | Spatial, temporal or statistical refinement |

The coverage matrix separates `validation_type`, `design_assessment`,
`execution_state` and `status`. VALIDATED is used only for narrow capabilities
supported by the actually executed analytical checks, not whole subsystems.
PARTIALLY_VALIDATED means bounded evidence exists but the broader stated
capability is not established. REGRESSION_ONLY and SMOKE_ONLY describe the
strongest available applicable evidence. NOT_VALIDATED means no adequate
physical demonstration was found. BROKEN means a workflow/acceptance contract
has a concrete defect; it does not diagnose the production model. NOT_RUN means
a suitable current-candidate run is pending. UNKNOWN means the available
information does not resolve the claim. Historical evidence retains its original
identity even when its reported status is PASS.

## Inventory and runner relationships

| Group | Entry and subordinate work | Evidence/outputs | Dependencies and integration |
| --- | --- | --- | --- |
| FieldSolver analytic smoke | `run_fieldsolver_v12_smoke.py` → production CLI → strict FieldArray reader | Plate phi and E; temporary HDF5 | CPU binaries, NumPy, h5py; normal CI |
| FieldSolver campaign | `run_fieldsolver_v12_campaign.py` → generated plate/annular configs → `fieldsolver_validation.py` | summaries, coarse/base/fine errors, optional scaling | CPU, optional OpenMP; normal CI smoke |
| Physical PV campaign | `run_fieldsolver_physical_validation.py` → geometry builder/solver/runtime → `physical_validation.py` | per-case configs, meshes, HDF5, metrics, plots, hashes, summary and release evidence | Gmsh, meshio, SciPy, scikit-fem; normal CI subset, release job |
| P2 closure | `run_p2_b_evidence.py` → imported PV evidence + new independent solves + quadrupole trajectories + direct-element parity | P2-B JSON/CSV, point clouds, logs, manifest and final marker | independent `p2_fem_reference.py`; mandatory release job |
| Extended FEM | `run_fem_release_supplement.py` → sphere + Elmer matching + Elmer separate meshes | three summaries and supplement hash report | ElmerGrid/ElmerSolver/modules; no workflow connection |
| P2 development studies | `run_p2_fem_study.py`, `run_p2_cpp_validation.py` | P1/P2 refinement and independent evaluator/assembly studies | useful design evidence, not substitutes for final aggregation |
| Geometry | `run_geometry_build_smoke.py`, `run_geometry_fieldsolver_e2e.py` | OCC primitives/booleans/STEP imports, names and dimensional tags; analytical generated-mesh solves | Gmsh/OCC; normal CI |
| Physics umbrella | `run_physics_suite.sh` → thermalization, flow, drift, mixtures, SC configs, reactions, IPM, TIMS, TWIMS, multi-event, output, diffusion, OU | suite manifest/logs and suite-specific results | Python/scientific stack; heterogeneous executable discovery |
| Physics analysis | `run_physics_analysis.sh` → thermal, transport, SC, reactions, IPM, TIMS, event/output analyzers | separate scientific summaries/figures | not automatically equivalent to runner success |
| Instrument umbrella | `run_instrument_suite.sh` → `run_instrument_tests.sh` → IMS/quadrupole or generic config execution | per-instrument exit counts, skips, manifests | six default keys; TIMS/TWIMS live in physics umbrella |
| Instrument analysis | `run_instrument_analysis.sh` → IMS, FTICR, LQIT, Orbitrap, TOF, quadrupole analyzers | frequencies, drift and stability summaries | separate step, some analyzers lack hard physical verdicts |
| Performance | `performance/run_performance_suite.sh` plus generators/thread analyzers | elapsed process time and scaling logs | CPU/hardware-dependent; GPU categories explicitly skipped by this legacy runner |
| SC performance | `tools/run_fem_sc_scaling.py` → `benchmark_fem_reaction` and optional real trajectories | per-phase costs, parity, HDF5, RSS, repeated medians | distinct from physical accuracy; optional |
| Publishing | `export_run_bundle.sh` | logs, figures, suite manifests and JSONs under results | excludes HDF5; not a complete general FieldSolver exporter |

All named primary entry scripts in the request exist. `validation/results/` and
`validation/runs/` are absent in this worktree at audit start; historical physical
results exist under `build/`. `validation/config/` is a small legacy separate
location. `validation/published/v1.0.0/physics/` contains a README placeholder.
`validation/logs/`, `validation/figures/` and the v1.0 report preserve older
summaries. The active quadrupole directory has 30 stored configs; the explicitly
old partial directory has 72 and is not an additional current validation suite.

There are two FTICR generator paths, multiple Orbitrap/quadrupole analyzers and
old spectrum-generation helpers. The authoritative runner mapping matters:
`run_instrument_analysis.sh` uses singular `analyze_orbitrap_frequency.py` and
`analyze_quad_stability.py`; older alternatives have different assumptions and
hardcoded data locations. `scripts/quarantined/README.md` documents a removed
personal-path spectrum helper. `tests/integrator/quarantined/` is not active
coverage. SC TODO notes describe proposed studies, not executed evidence.

## Static FieldSolver: physical chain and coverage

All electrostatic comparisons use volts, metres, V/m and coulombs. Homogeneous
vacuum Laplace problems do not certify dielectric, nonlinear-material or
time-dependent Maxwell physics. The independent continuum references are
`phi=V0+(V1-V0)z/L`, coaxial logarithmic potential with `Er ∝ 1/r`, and spherical
`phi=A+B/r`, `Er=B/r²`. Gaussian-surface flux gives charge; capacitance follows
from charge divided by applied voltage. This is not an independent measurement
of an electrode capacitance matrix.

| Case | Physical chain and reference | Resolution/acceptance design |
| --- | --- | --- |
| PV-01 | Dirichlet plates → Cartesian phi/E → affine analytic solution; FD, RZ FEM and tetra FEM | FD default 31×61, explicit RZ FEM 19×41, generated cube tetra mesh. phi normalized max ≤0.002; relative vector E RMS ≤0.005; transverse max ≤0.001 V/m. Smoke plate helper also has tighter 1e-6 absolute checks. |
| PV-02 | Coaxial capacitor → common sample cloud, phi/E and two flux radii → logarithmic solution | FD 45×141; RZ FEM 27×81; generated annulus for tetra. phi ≤0.005, E ≤0.015, each charge/radius-consistency error ≤0.02. Samples avoid singular/invalid regions. |
| PV-03 | Plate and coaxial FD/RZ FEM comparison → common-grid residuals | Same continuum BCs; useful cross-backend consistency, not fully independent D. Limits are in exported threshold table. |
| PV-04 | RZ FEM versus tetra fields on multiple azimuths → analytic gate first, then symmetry/parity | Relative E difference ≤0.03; several symmetry measures ≤0.01. Vanishing components use characteristic-field normalization and absolute diagnostics. Shared geometry assumptions remain. |
| PV-05 | Nonzero Neumann +g and −g → affine phi/E and sign reversal on all three backends | RZ fixture 31×61, cube tetra. Separate signed runs prevent zero-field/sign mistakes from passing; exact metrics and limits in threshold CSV. |
| PV-06 | Floating annular conductor with +Q/−Q → solved potential, equipotential spread and Gaussian flux | FD 45×141, RZ FEM 31×91, tetra annulus. Signed voltage/field/charge comparisons; P2 closure adds independent zero/positive/negative charge solves. |
| PV-07 | Multiple electrode basis fields → direct combined solve and runtime superposition → field/trajectory comparisons | Checks axes/masks/provenance and nontrivial scaling. A runtime-scale negative control tests composition, not just linear algebra. |
| PV-08 | Native RZ and tetra mesh refinement → analytic errors, monotonicity, fitted finest-level orders and finest accuracy | ≥3 successful levels; tetra requested h=2,1.5,1,0.75,0.5 mm. Potential/field order floors: FD 1.5/1.2, RZ FEM 1.5/0.8, tetra 1.3/0.7. Fit R² gates also apply. Cartesian sampling studies are separately reported. |
| PV-09 | Generated tetra mesh → separate scikit-fem assembly/solve → same physical observables | Independent implementation (D), shared mesh/BCs. Checks actual imported connectivity; dependency failure is not a successful skip. Not experimental evidence. |
| PV-10 | Generated field versus analytic homogeneous acceleration → identical particle input → trajectory times/positions/velocities/energy | Runtime scales 1 and 0.4, timestep and half timestep; requires actual endpoint timing. Controls: zero FieldArray, reversed Ez, perturbed trajectory and wrong runtime scale. |

`diagnostics/physical_thresholds.csv` preserves every committed PV metric, units,
normalization, comparison direction, gated flag and rationale. It is the exact
threshold inventory, rather than a rounded prose transcription. Numerical grids
are generated by the runner; retained per-case configs are the source of truth
for executed mesh counts, not requested Gmsh sizes alone.

The separate sphere campaign uses seven requested sizes (4, 2.8, 2, 1.4, 1,
0.7, 0.5 mm), P1 and P2, three interior radii, 10×20 angular samples and doubled
quadrature. Finest bounds: phi 1.5%/0.5%, vector E 5%/1.5%, transverse E 4%/1%,
charge 2%/1% for P1/P2. Potential/field order floors are 1/0.5. These are
predeclared engineering accuracy targets with geometry error, not universal
finite-element error bounds. Straight-sided curved boundaries limit potential
order; quadratic basis functions alone do not remove boundary faceting error.

Elmer compares plate/coaxial/sphere, both orders. Matching-mesh potential/E/flux
parity limits are 1e-7/1e-6/1e-6. The separate-mesh run uses size factor 0.9 and
requires each solver to satisfy analytical/refinement gates; cross-mesh parity
is diagnostic. Elmer independently assembles and solves, but shares Gmsh/OCC
geometry and the local evaluation bridge. This supports D+C+F, not complete
independence of geometry and postprocessing. Interior parity excludes ambiguous
tetrahedral faces with barycentric margin 0.02 and ≥50% retained surface samples;
full analytical flux uses the original surface samples.

Potential accuracy and vector-field accuracy are both tested. Mesh refinement
is distinct from FieldArray sampling: PV-08 records native and Cartesian errors;
P2-B compares direct element evaluation, sampled maps, Python RK4 trajectories
and the production runtime across map resolutions. The Python RK4 reference is
independent code but shares the integration family and some field evaluators.
It is not an experimental dynamics reference. `stored_field` interpolation has
its own error; an accurate FEM potential does not certify an arbitrarily coarse
Cartesian map. CTests cover `trilinear_phi_gradient` contracts, but this audit
does not find a comparable broad release accuracy campaign for that alternative.

Thresholds are generally scientifically directed and substantially below the
error of a zero solution. Many numeric values are empirical policy targets;
rationale strings such as “analytical field target” are not derivations of a
guaranteed uncertainty. Convergence orders, finite norms, signed controls,
required point coverage and dependency rejection are stronger than loose scalar
absolute checks. Their successful negative-control tests are valuable evidence
about the validation machinery, not new measured physical accuracy.

### Final verdict semantics

The physical runner emits its own selected-case verdict; a release preset with
only PV-01/PV-05 selected can legitimately emit its local RELEASE_PASS. Selection
must be read alongside the verdict. The P2-B aggregator imports campaign
summaries, derives functional rows, runs additional solves/parity/trajectories,
checks test-log markers and provenance, classifies, and emits
`ICARION_FIELDSOLVER_V1_2_RELEASE_PASS` only for its promotion-candidate decision
with no explicit FAIL rows. It currently does not include the FEM supplement,
nor provide the complete integrity guarantees in F01–F03.

The release workflow runs full CTests, FieldSolver pytest, selected P1 compatibility
PV-01/PV-05/PV-07, full P2 PV campaign, then P2-B. Physical subprocess statuses
are captured while allowing the closure step to inspect failures. This does not
remove the need for strict acceptance of all imported statuses and identities.

## Ion motion, collisions and reactions

RK4 tests compare constant acceleration, harmonic motion and exponential decay.
RK45 adds adaptive rejection/restoration and order checks. Boris compares uniform
E acceleration, cyclotron motion, E×B drift and long-time energy. These analytical
ODE checks were run in this audit. Boundary tests cover absorption, reflection,
inward finite diffuse/thermal velocities and deterministic event signatures.
Domain transition and endpoint tests cover coordinate transforms, apertures,
birth/death and output timing. These are implementation checks, not validated
physical surface interaction coefficients. RF/waveform tests and LQIT trapping
provide limited time-dependent-field checks, not arbitrary RF device validation.

Collision kernel tests use momentum reconstruction and two-body kinetic energy
(e.g. H3O+/He, seed 42, 1000 randomized trials, 1e-10 energy tolerance), gas
velocity sampling, cross-section/temperature scaling and mixture bookkeeping.
Momentum reconstructed by definition is not a second independent neutral-output
test. Handler thermalization and convergence tests probe emergent temperature
and isotropy. GR-HSS has projected-area, resolved-geometry, mass/provenance and
He thermalization fixtures; legacy EHSS has separate compatibility tests.
CPU/GPU parity shares physical assumptions and is B, not experimental validation.
CPU stubs and unavailable GPU branches must not be reported as exercised CUDA.

The historical thermalization sweep is 3 temperatures ×5 pressures ×2 models
×3 species, 10,000 ions per reported historical configuration. Equipartition
and Maxwell speed moments are theoretical references. A temperature-derived
RMS speed is not an independent validation of the entire velocity distribution.
Quality bands 2.5/5/10% and mostly single-seed runs lack a uniform confidence-
interval or effective-independent-sample treatment. This is C with limited
statistics, not E. Thermalization does not establish diffusion or mobility.

Drift compares velocity-derived K with reduced-mobility inputs, ideal-gas scaling
and selected gas mixtures; Blanc's law is a low-field model relation. Database
mobility/CCS values can be shared with simulation inputs, so these checks do not
constitute independent measured transport validation. Diffusion measures centered
MSD slope/6 and compares kBTK/q; it is presently ungated and uses database K.
OU comparison does have temperature-based acceptance. Multi-event and output
diagnostic suites test event/output contracts and finite statistics; IPM's mini
precompute/runtime gate explicitly disclaims high-fidelity mobility accuracy.

Reaction fixtures include probability extremes, competing channels, second/third
order density factors, product/species metadata, Arrhenius laws and two-species
equilibrium with neutral pressure. Kinetic analyzers fit first-order exponential
decay and inspect competing/sequential/equilibrium scenarios. The runner's success
does not enforce those fits. Fixed branching windows are sampling checks, not
full network uncertainty analysis. No audited evidence establishes general
reaction-network stiffness convergence, arbitrary reaction energetics, neutral
product momentum conservation or agreement with measured kinetic networks.

## Instrument coverage

| Instrument | Actual evidence | Limitations |
| --- | --- | --- |
| IMS | Constant-field acceleration/scaling CTests; HSS smoke; friction mobility; historical drift/arrival analyses | Hidden/may-fail HSS/GR-HSS mobility fixtures; no global precision claim |
| TIMS | Separate physics driver; mobility-dependent elution and at least one eluted ion/species | Ordering is primary gate; separation/theory errors can be WARN, not quantitative elution certification |
| TWIMS | Generated 40-ring phases → preprocessing → field-array scaling/RF overlay → collisional runtime | A/B workflow evidence; no calibrated travelling-wave transmission/mobility benchmark |
| LQIT | Stable/unstable q examples, mass-selective retention and historical RF-ramp/secular analyses | Finite observation time and initial-condition dependence; no full experimental stability map |
| Quadrupole | Active analyzer uses arrival/transmission with empirical ≥80% stable threshold and Mathieu reference; legacy alternative uses final confinement | 30 active versus 72 old partial configs; named CTest largely formula-based, not production transmission |
| TOF | Acceleration, mass ordering and sqrt(m) relations; flight-time analyzer | Simple fields/geometries, not instrument resolution/calibration |
| Orbitrap | Production axial oscillation/amplitude and mass-ratio checks plus frequency analyzers | Model curvature reference can share formulas; finite-window frequency resolution matters |
| FT-ICR | Named instrument CTest mostly qB/(2πm) formula checks; Boris tests actual magnetic trajectories; historical frequency analysis | Full instrument frequency analyzer not run here; its printed quality grade is not a strict global gate |

No group above was assigned E from a database constant or historical report
alone. Experimental comparison is useful future work, not automatically a v1.2
static-FEM release blocker.

## Space charge and performance

Direct Coulomb tests cover signed pairs, self exclusion, inactive/unborn sources,
force balance and production RK4 pair trajectories. The pair invariant is
`K + k q1 q2/r`; the test normalizes momentum by a nonzero physical scale and
requires energy improvement under timestep halving. This narrow test passed here.

Grid tests cover CIC weights/charge conservation, upper-node handling, source
removal, homogeneous correction boundaries, Poisson manufactured convergence,
point-charge/sphere potentials and direct/grid comparisons. Finite grounded
boundaries and a free-space direct sum are different models. Broad 30–45%
potential tolerances are useful gross guards, not precision SC validation.
Deposition, Poisson, interpolation/self-force and collective trajectory errors
must remain distinct. The grid does not inherit FEM electrode correctness from
the static FieldSolver. GPU placeholder success is not GPU SC validation.

Experimental FEM reaction coupling has unusually useful targeted evidence:
grounded-plane image forces, signed two/eight-ion fields, mesh/box refinement,
adjoint force/energy derivatives, RK4/RK45 retry and element-crossing trajectories,
and comparison with independently integrated image-charge dynamics. Finite-box
versus infinite-plane differences are explicitly bounded. Scope is homogeneous
vacuum P1, fixed complete Dirichlet electrodes, one transport domain and supported
integrators. These historical tests are not certification for dielectric media,
floating dynamic electrodes, arbitrary meshes, driven RF energy conservation or
large clouds. Full current FieldSolverContracts (which includes the FEM reaction
fixtures) remains mandatory in final validation; it was not rerun in this audit.

Legacy SC expansion is not the authoritative reference (F09). Adaptive SC parity
uses 200 ions and RK4/RK45, with 1e-5 m/0.1 m/s bounds; it is B, shares forces,
uses hardcoded legacy paths and lacks explicit finite-value rejection in its
final greater-than checks. It must not replace analytical pair/image tests.

Performance generators cover 100–100,000 ions, model overhead, threads and run
length; thread-scaling and legacy GPU scripts are separate entry points. The
main performance runner still explicitly disables/skips its GPU categories.
Process elapsed time includes startup and I/O. CPU architecture, build flags,
OpenMP/BLAS threads, scheduler load, GPU/CUDA availability and output cadence
change the result. No portable quantitative runtime regression limit was found.
Use performance as non-blocking information unless a matched-hardware envelope
is separately agreed.

Retained current-adjoint SC measurements from 2026-09-27 use a Ryzen 9 7950X,
one thread, three repeats and dirty-source provenance. At 10k ions the short
four-nanosecond RK4 example is about 13.1 s without energy output; that is not
evidence of general useful 100k-ion throughput. Large-N algorithm development
belongs after the scoped release.

## Provenance, retained results and reproducibility

`diagnostics/historical_evidence.json` inventories 34 relevant local summaries
with their present checksums and available identity fields. It does not assert
that every referenced raw byte has been independently revalidated.

- `build/release-validation-1661e979/closure/release_evidence.json` reports the
  final marker for clean `1661e979`. Its FEM supplement is also PASS and records
  the same clean source. This is historical acceptance, not current acceptance.
- `build/spherical-capacitor-20260930-c/summary.json` and October 1/2 Elmer summaries
  are retained. Matching-mesh Elmer reports 88 checks; separate meshes 58. They
  document valuable pre-repair C/D/F evidence, not universal continuum accuracy.
- October 6 P1 compatibility and smaller analytical summaries identify current
  HEAD `f53a824c`, but have selected-case scope and predate the full present
  uncommitted state. The smaller run selects PV-01/PV-05 only. Their PASS labels
  do not cover a full P2/supplement campaign.
- `validation/VALIDATION_REPORT_v1.0.0.md` and retained logs carry historical
  scientific claims. They must remain historical. Most lack a complete portable
  chain of source, binary, exact configs, reference provenance and uncertainty.
- Einzel results contain actual initial arrays, trajectory/field metadata,
  generated study configs/logs and quantitative JSON/CSV. Study configs contain
  original absolute paths and should be regenerated after relocation. Repository
  PNGs illustrate one measured case; they are not live recalculated proof.

A reproducible final bundle needs source identity including dirty status, build
options and binary checksums, dependency versions, exact inputs/seed/count,
backend/resolution, raw artifact checksums, reference/evaluator identity, committed
thresholds, process statuses and expected-case inventory. Existing FieldSolver
manifests provide much of this, but acceptance must verify the links, not merely
record them. Legacy exporter coverage is incomplete for FieldSolver layouts.

## Einzel tutorial assessment

The example supplies a shared segmented RZ geometry, 0/+100 V comparison,
identical stored initial positions/velocities and exact zero reference field.
It uses first positive-z segment crossings, interpolates positions/velocities,
counts each ion once and excludes dead endpoints. Transmission/acceptance use
injected ions; radii use crossing ions. Target placement avoids immediate
absorbing-boundary ambiguity. The finite-domain cutoff is not called an electrode
impact. Potential-sampled energy checks acknowledge stored-field interpolation.

The three PNGs now reside in the nonignored `figures/` directory and are embedded
in the README. `FieldSolverEinzelLensExample` is registered in CMake and included
in normal FieldSolver CI, with Matplotlib declared there. Full Linux release
CTest selection includes it; release-job dependencies need F05. The test passed
here with 16 ions, without imposing a chosen focusing improvement. The 256-ion
R90/voltage/refinement results are B/F application evidence; the zero-field
ballistic reference adds C. No E or arbitrary-lens accuracy claim is justified.

## Release recommendation

Do not proceed directly to the complete campaign as an authoritative final
acceptance run. First resolve F01–F05 and define which legacy non-FieldSolver
claims are part of the release gate. Resolve relevant config and false-success
contracts before those suites are used. Do not relax physical thresholds.

Then freeze a separately authorized clean local source/build identity and execute
the ordered plan. Regenerate full P2, P1 compatibility, P2-B closure, sphere/Elmer
supplement, full CTests/Python tests and package checks from the same source.
Run the scoped non-FieldSolver suites with explicit analysis acceptance; retain
all failures and missing cases. Broad experimental studies, scalable 100k SC and
additional tutorials are not necessary prerequisites for this scoped release.
