# FieldSolver + Space Charge release scope

Space charge and its trajectory coupling are part of the intended release, not
an optional downstream device study. Device-specific artwork, import tools and
studies are outside the repository scope. Generic meshing/refinement stays.

Further SC scaling and extended coupling are outside the v1.2 scope.
Existing regressions and experimental limits remain applicable.

## Accepted scope and evidence

### Final local acceptance (2026-09-30)

Implementation `cdee993e` passed 89/89 Linux CTests, 180 Python tests, 17 P1
compatibility gates, 60 P2 gates and the final independent P2-B closure:
`ICARION_FIELDSOLVER_V1_2_RELEASE_PASS`. The Linux extracted package and native
Windows build, six selected tests and installed-tree workflow also passed.
The [release notes](../../../docs/releases/RELEASE_NOTES_v1.2.0.md) describe current scope
and validation coverage. These dated results remain historical evidence.
No physical threshold was relaxed.

This is completed **local, scope-limited acceptance**, not publication or
promotion of `fem_reaction` to stable. Its supported experimental boundary is
P1 homogeneous vacuum, complete fixed Dirichlet electrodes, one transport domain
and RK4/RK45. The historical measurements below retain their original dates;
the corresponding regression fixtures also ran in the final suite.

| Contract | Accepted evidence | Limits / future work outside this acceptance |
|---|---|---|
| Free-space Coulomb | Pair fields, self exclusion, signed sources, force balance; RK4 pair energy test | Broader mixed-sign sweeps for future approximate methods |
| Fixed-electrode response | Grounded-plane mesh/extent checks, signed superposition and eight-ion field/trajectory spatial refinement | Device-specific error budgets are not certified |
| Synchronized trajectories | RK4/RK45 refinement, single/eight-ion mesh crossings, spatial path refinement, retry-state restoration, off-grid births and strict minimum-step failure | Longer and application-specific trajectory studies |
| Energy | Adjoint consistency, signed two/eight-ion trajectories, smooth/crossing regressions and opt-in HDF5 energy components; driven population-change output checks | No conservation claim for externally driven RF |
| Config and HDF5 | Generic end-to-end examples, mesh/provenance contracts, stored trajectories and installed-workflow checks | Dynamic SC snapshots remain unsupported |
| Performance | Current adjoint update/energy benchmark and short real RK4/RK45 runs at 1k/10k; retained raw evidence in `FEM_SC_SCALING.md` | No general 10–100k-ion promise; representative instrument workloads remain separate |

These are separate contracts. Passing a free-space test must not be reported as
validation of electrode coupling, and software tests do not imply arbitrary
instrument accuracy. The legacy `VALIDATION_BENCH_TODO.md` is a proposal, not
executed release evidence.

## Isolated pair energy (2026-09-26)

`test_space_charge_model_direct.cpp` integrates two equal singly charged ions
(50 u each, 2 micrometres initial separation) from rest for 50 ns. It uses the
production direct model, force registry and RK4 stage-refresh implementation.
No external fields, electrodes, collisions or softening are present.

At every accepted step the independent invariant is
`K + k*q*q/r`; momentum is compared with `sqrt(m*initial_energy)`, not a zero
reference momentum. Maximum relative energy drift must improve by at least 8x
at each timestep halving and be below 1e-5 at 16 steps. Normalized momentum must
remain below 1e-12. This is not a proof of exact energy preservation by RK4.

Observed 2026-09-26: energy drift 1.36931e-5 / 1.46721e-6 / 1.23463e-7 for
4 / 8 / 16 steps; all 143 assertions passed.

```sh
cmake --build build --target test_space_charge_model_direct -j2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 \
  build/tests/physics/spacecharge/test_space_charge_model_direct '[physics-reference]'
```

## Eight-ion cloud gates (2026-09-27)

The `[cloud-spatial]` and `[cloud-convergence]` fixtures in
`test_fem_reaction_physics.cpp` pass with 39846 assertions in two test cases.
Both run automatically in `FieldSolverContracts`. These metre-scale numerical
fixtures are not instrument operating parameters or a large-cloud performance test.

### Spatial field accuracy, independent image-charge reference

Eight ions have x coordinates -0.37/0.25 m, y -0.29/0.25 m and heights
0.43/0.81 m. Equal positive and alternating signed charges are checked against
analytic mirror charges at a grounded plane. The maximum per-ion field error
is normalized by the sum of image-field magnitudes, so direct pair fields and
mixed-sign cancellation cannot hide electrode-response errors.

Predeclared gates: error decreases at each refinement (1, 2, 4), finest error
<8%, expanded-box error <8%, and distant-wall sensitivity <1% using that same
normalization. The grounded finite box is not exactly an infinite plane.

| Charge pattern | Refinement 1 | Refinement 2 | Refinement 4 | Expanded box | Wall sensitivity |
|---|---:|---:|---:|---:|---:|
| Positive | 40.9293% | 13.9857% | 6.52076% | 6.54203% | 0.327864% |
| Alternating | 20.7381% | 10.1874% | 5.99260% | 5.99196% | 0.00273164% |

### Temporal trajectory convergence at fixed mesh

Eight 1000 u ions in a grounded 125-node unit cube travel for 3 s. Every ion
must visit at least two tetrahedra. Production RK45 stage coupling is used;
the fixture advances accepted time itself, not through SimulationEngine.
Energy drift is normalized by K_initial + |U_pair_initial| + |U_induced_initial|.
State error is max_i(|dx_i| + duration*|dv_i|) against the 1e-12 run.

Predeclared gates: tightening atol=rtol from 1e-6 to 1e-11 improves energy drift
and state error; tight drift <1e-7, tight state error <1e-6 m; reference stability
between 1e-12 and 1e-13 <1e-8 m. No universal tolerance prescription is implied.

| Charge pattern | Loose drift | Tight drift | Tight state error | Reference stability |
|---|---:|---:|---:|---:|
| Positive | 4.76367e-5 | 7.86653e-9 | 1.38393e-8 m | 1.39430e-9 m |
| Alternating | 3.89325e-5 | 1.05369e-8 | 1.42114e-8 m | 2.13548e-9 m |

Reproduce and retain both metrics and Catch2 results:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 \
  build/tests/physics/fieldsolver/test_fieldsolver_contracts \
  '[cloud-spatial],[cloud-convergence]' > build/sc-cloud-validation.log 2>&1
```

### Spatial convergence of coupled trajectories

`[cloud-path-spatial]` advances the same eight-ion near-plane cloud from rest,
with 10 u masses, for 0.2 s. An independent synchronized velocity-Verlet solver
uses analytic direct and mirror-charge forces, including self images. Its 4096
and 8192 step endpoints agree to <1e-6 of the force-induced state change.
Production FEM/RK4 uses 16 steps; 32 steps on the finest mesh differ by <1e-3
on that normalization. These temporal gates are separate from mesh refinement.

The norm is max_i(|dx_i| + duration*|dv_i|), divided by the reference's change
from the initial rest state, not by absolute starting coordinates. This checks
the total coupled motion; unlike the field-only gate, it does not isolate the
reaction contribution from direct pairs. Predeclared spatial gates require
decreasing errors for refinements 1, 2, 4 and finest error <8%.

Observed: positive charges 14.8054% / 3.97203% / 1.75194%; alternating charges
12.7887% / 6.27172% / 3.07782%. All 364 assertions pass. This is a short-path
finite-box versus infinite-plane check, not a long-time device certificate.
Raw local output: `build/sc-cloud-path-validation.log`.

### Driven population-change HDF5 acceptance

The portable project test builds a grounded unit box with a disjoint internal
box electrode at [0.7,0.4,0.4]–[0.8,0.6,0.6] m. Using disjoint conductors avoids
incompatible Dirichlet values at shared corners. The same mesh and fixed-electrode
contract are used for the external basis and the homogeneous SC correction.
Physical group names have `_surface` suffixes rather than reserved axis-boundary
names such as `z_min`.

Three H3O+ ions exercise birth at 20 ns and absorption at a transport-domain
boundary inside the vacuum mesh over a 60 ns run. Collisions are disabled.
Zero-drive, DC-only and DC+RF runs distinguish both applied contributions (RF
10 MHz, phase 0.3 rad). Every saved frame checks population against birth/death
timestamps, recomputes kinetic and pair energies from the included states, and
checks finite induced energy and the component sum. This verifies data/coupling
contracts, not a quantitative analytic RF trajectory or energy conservation.

This test exposed and corrected two endpoint inconsistencies: post-integration
absorption timestamps referred to the step start, and endpoint births were not
included until the next snapshot. SC steps now stop at scheduled births and
activate them before endpoint diagnostics; newborn clocks start at that endpoint.
Absorption is timestamped at the accepted endpoint, not an interpolated physical
impact time. Separate RK4/RK45 tests check 0.75 ns and 1e-5 ns births with 1 ns
nominal steps against exact free-flight displacement and the final particle
clock. Fixed-step integration restores its configured step after event clipping;
a bounded force-update count guards against retaining a tiny event remainder.

## Historical development evidence and continuing limits

Verification on 2026-09-27: complete build and 89/89 CTest targets passed
(`build/sc-population-full-ctest.log`). After the final tiny-event step-size
recovery change, rebuilt and reran 26 affected regression targets, all passing
(`build/sc-population-final-regressions.log`); the off-grid/tiny-birth test also
passed all 20 assertions independently (`build/sc-birth-event-validation.log`).
Those September 27 runs were development evidence, not the final acceptance.
They are superseded for release status by the clean `cdee993e` run above.
GPU-named tests do not establish validated GPU space charge.

The adjoint correction reduces the finest fixture's 1.024% force/energy defect
to 1.86e-9 of the reference force. Signed two-ion derivatives and short-trajectory
energy refinement now pass without relaxing the original spatial gates.
The single-ion 3 s crossing fixture now meets its energy gate at strict RK45
tolerance 1e-11, with verified rejected-trial restoration. The 1e-9 run does not
meet that gate; these settings are not universal accuracy prescriptions.
Signed two-ion trajectory energy refinement and opt-in HDF5 component output now
exist, with independent pair/kinetic checks from saved states and multi-flush
alignment tests. Eight-ion signed cloud field refinement and fixed-mesh temporal
convergence now pass, as do spatial coupled paths and the driven population-change
workflow. This does not substitute for dynamic field snapshots or general
instrument accuracy.
Current two-solve-per-update measurements and optional energy costs are now
recorded in `FEM_SC_SCALING.md`, including real short RK4/RK45 trajectories.
The O(N^2) direct-pair bottleneck remains; only the measured fixture scope is claimed.

The final builds, tests, PV campaign and platform checks have now completed as
recorded in the combined report. No further feature expansion is required for
this limited local acceptance. Publishing/tagging, stable FEM-SC promotion and
wider physical/performance claims remain separate decisions.
