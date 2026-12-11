# FEM reaction-field physical references

Run from the repository root (no Gmsh/Python dependency for these fixtures):

```sh
cmake --build build --target test_fieldsolver_contracts -j2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 \
  build/tests/physics/fieldsolver/test_fieldsolver_contracts '[physics-reference]'
```

These tests also run in the existing `FieldSolverContracts` CTest target. Fixtures
use unique temporary directories, cleaned on exit, and conforming structured
Kuhn tetrahedra. Production P1 FEM, SC model, force registry and RK strategies are
used; no alternative runtime force implementation is introduced.

## Independent plane-image reference

A charge q at height d above an infinite grounded plane has an image -q at -d:
`E_z = -k*q/(4*d*d)`, hence `F_z = -k*q*q/(4*d*d)` for either charge sign.
See [Richard Fitzpatrick, Method of Images](https://farside.ph.utexas.edu/teaching/em/lectures/node64.html).
For a particle released from rest, set `A=k*q*q/(4*m)` and `u=z/d`. The energy
integral gives
`t=sqrt(d^3/(2*A))*(acos(sqrt(u))+sqrt(u*(1-u)))`.
The test inverts this expression by bisection: its trajectory reference does not
reuse the numerical integrator or FEM field.

The production reaction solver requires a closed, fully Dirichlet boundary.
We therefore use a grounded box `[-8,8] x [-8,8] x [0,8]` m, not an infinite plane.
The ion starts at `(0.07,-0.09,0.83)` m. Nonuniform base intervals are subdivided
by factors 1, 2 and 4. The temporal step is 0.025 s over a 0.2 s trajectory.
These are deliberately metre-scale numerical fixtures, not instrument parameters.

Observed on 2026-09-18:

| Refinement | Relative field-vector error | Position error / analytic displacement |
|---|---:|---:|
| 1 | 54.69% | 54.69% |
| 2 | 14.50% | 14.50% |
| 4 | 4.38% | 4.37% |

Both errors must decrease at each refinement, and the finest must be below 8%.
The displacement normalization prevents a small displacement from hiding error
behind a large initial position. Attraction and reversal of E under q -> -q are
checked separately.

Moving distant walls to +/-16 m and z=16 m while retaining local intervals
changes the finest field by 0.536% of the analytic field (gate: below 1%). This
is a truncation-sensitivity check, **not a rigorous bound on infinite-domain
error**, and refinement is not asserted to converge exactly to the plane solution.

Two ions at heights 0.43 and 0.61 m are also compared to direct Coulomb forces
plus independently evaluated mirror charges, for equal and opposite signs.
Errors normalized by the sum of image-field magnitudes are 1.56–15.31% (gate:
below 20%). This avoids dividing by a cancelling field or hiding image error
behind a dominant direct pair force. It explicitly exposes the limited accuracy
of this mesh near electrodes; it is not a percent-level accuracy certification.

## Exact pair and signed-superposition contracts

A separate small-box test verifies the sum of single-source electrode responses
plus the analytic unsoftened pair field, with either second-charge sign. After
subtracting the electrode response, the two pair forces must be equal and
opposite to relative 1e-10. This is an algebra/coupling check, **not an independent
continuum validation of the FEM response**. Total ion momentum need not be
conserved in the presence of fixed electrodes.

## Temporal convergence through SimulationEngine

A fixed 27-node unit-cube mesh isolates time-integration error from spatial error.
The state norm combines position error and velocity error multiplied by the
0.2 s duration. RK4 with 256 steps is the reference; agreement with 128 steps
must be better than 1e-12 m in this norm.

| Integration | State error against fixed-mesh reference |
|---|---:|
| RK4, 2 steps | 4.25e-8 m |
| RK4, 4 steps | 3.12e-9 m |
| RK4, 8 steps | 2.12e-10 m |
| RK45, atol=rtol=1e-5 | 2.82e-8 m |
| RK45, atol=rtol=1e-10 | 5.33e-12 m |

Each RK4 halving must improve the error by at least a factor of eight. Tight
RK45 must outperform loose RK45 and be below 1e-8 m. All runs must reach the
requested time with an active ion and stage-refresh updates. The smooth short
path avoids tetrahedron crossings; P1 gradient discontinuities mean this order
is **not promised for arbitrary mesh-crossing trajectories**. Existing engine
tests separately check persisted HDF5 times/positions.

## Induced-energy consistency audit before correction (2026-09-26)

Run the same test executable with `[energy-audit]`. The reaction solver now exposes
potential and field from one shared solve through `sample_response`; at the time
of this initial audit the runtime used the target-gradient field. No energy HDF5 channel is
introduced by this diagnostic.

For grounded electrodes the induced contribution is `U = 1/2 sum(q_i phi_R(x_i))`,
excluding singular direct self energy and externally applied voltages. In the
single-charge plane reference this is `-k*q*q/(4*z)`, not twice that value;
see [Fitzpatrick's image-charge energy derivation](https://farside.ph.utexas.edu/teaching/355/Surveyhtml/node85.html).
This audit uses the finite box of the plane-image fixture, with source position
`(0.07, -0.09, 0.8317)` m strictly inside an element at each refinement. Element
identity is checked for every displaced sample; the original plane-force fixture
at z=0.83 m lies on an internal face of the finest mesh and is unsuitable for a
smooth derivative audit.
It recomputes the response after moving both source and target by +/-1e-4 m and
+/-5e-5 m. The two central-difference forces agree within 1e-5 of the analytic
plane force. A separate fixed-source differentiation checks that sampled E is
indeed minus the target gradient of phi (tolerance 1e-7 on the same scale).

| Mesh refinement | Energy error vs plane | Difference between q E_z and -dU/dz / plane force | Energy-derived force error vs plane |
|---|---:|---:|---:|
| 1 | 2.541% | 4.249% | 19.430% |
| 2 | 0.217% | 1.245% | 0.777% |
| 4 | 0.083% | 1.024% | 0.045% |

**Before correction, discrete energy consistency was not established:** none met the diagnostic
1e-5 consistency criterion. Refinement reduces but does not eliminate the defect.
The automated test validates the sampling path, finite-difference stability and
energy-reference improvement; its passing status does **not** certify force/energy
consistency. Before correction `energy_consistent_at_1e-5` was false for all three cases;
the corrected test now asserts and prints the adjoint result described below.

The original boundary-Coulomb interpolation and target-gradient evaluation do not
enforce a symmetric discrete reaction kernel. Differentiating the discrete
induced energy must include source dependence as well as target dependence. This
explains why a correct gradient for frozen sources need not be the gradient of
the moving-particle energy. Smaller RK timesteps cannot remove that spatial
discrepancy. This test covers one coordinate and one charge; it is not a full
multi-ion, mesh-crossing or long-trajectory conservation test.

## Adjoint energy-gradient correction (2026-09-26)

The runtime now uses `energy_consistent_fields(sources)`; `electric_fields` and
`sample_response` retain their raw frozen-source potential/gradient meanings for
diagnostics. The corrected particle field is not advertised as the gradient of
that raw potential with the sources held fixed.

Let `d` be the P1 nodal particle-charge load, `g` the negative Coulomb boundary
potential, `A=K_ff` and `B=K_fb`. The unchanged response has `phi_f=-A^-1 B g`.
For `U=1/2 d^T phi`, solve `A lambda=d_f` and form `w=d_b-B^T lambda`. Then

```
F_i/q_i = 1/2 E_raw(x_i) + k/2 sum_b w_b (b-x_i)/|b-x_i|^3
```

The first term differentiates the target interpolation; the second differentiates
the source-dependent boundary values. Boundary-node load contributions `d_b` are
retained, including in meshes with no free nodes. No division by particle charge
is performed, so neutral probes have a defined continuous limit. Direct Coulomb
pairs remain separate and are counted only once. One extra solve reuses the
existing reduced operator; solve timings include both solves.

For the three meshes above, corrected force/energy defects are 3.51e-9, 2.02e-9
and 1.86e-9 of the plane-force scale. The unchanged 1e-5 consistency gate now
passes. The test still reports the old raw-gradient defect for comparison.
Additional tests differentiate the two-ion induced energy in all three axes for
equal/opposite signs, on meshes with and without free nodes, and check neutral
and empty inputs. Signed superposition and exact direct pair forces are retained.

The existing plane-image field errors become 33.45% / 7.64% / 1.98%; corresponding
trajectory errors become 33.46% / 7.64% / 1.97%. The distant-wall effect is 0.534%.
Two-ion mirror-reference errors are 1.12–6.85% on the existing scale. Existing
spatial gates were not relaxed. Fixed-mesh RK4 state errors at 2/4/8 steps are
3.64e-8 / 2.61e-9 / 1.75e-10 m; RK45 loose/tight errors are 2.17e-8 / 7.07e-12 m.

A production-coupled single-ion RK4 trajectory on the 27-node box also checks
`K + 1/2 q phi_R` at every accepted step. With the same 0.2 s duration and smooth
interior start `(0.31,0.27,0.21)` m, maximum relative energy drift at 2/4/8 steps
is 1.63e-8 / 4.80e-10 / 1.33e-11. Each halving must improve by at least 8x and
the finest drift must be below 1e-7. This is a short, single-particle temporal
regression, not a long-trajectory or arbitrary mesh-crossing guarantee.

The old coarse-cube assertion of zero lateral response was a property of its
frozen-source target gradient, not a symmetry of its triangulated energy operator.
The corrected fixture keeps its analytically differentiated z-force check;
all-axis energy consistency is covered independently by the new tests.

## Internal-face crossings and adaptive retries (2026-09-26)

Run the same executable with `[mesh-crossing]`. This fixed-mesh test uses the
production RK4/RK45 batch strategies, stage refresh, force registry and FEM-SC
model; the test harness advances time and caps the final step. It is not a new
SimulationEngine/HDF5 test (those remain covered separately).

The unit box has 125 nodes with axes `{0,0.25,0.5,0.75,1}` m. A singly charged
1000 u ion starts at `(0.18,0.29,0.37)` m with velocity `(0.15,0.03,0.015)` m/s.
The 3 s path is 15 times longer than the smooth-path fixture, with accepted
endpoints in five tetrahedra; it remains in vacuum and has no collisions or external forces.
This deliberately numerical fixture does not represent an instrument operating
time or prove indefinite confinement.

Energy is `K + 1/2 q phi_R`. Reported drift is the maximum absolute change at
accepted endpoints divided by `K_initial + abs(U_initial)`, not a potentially
cancelling total energy. Different runs have different sampled times; this is not
a continuous-time supremum bound. RK45 uses `atol=rtol`, a 0.1 s step cap and
`accept_at_dt_min=false`. All cases must visit at least four distinct tetrahedra.

| Method | Steps or tolerance | Accepted | Rejected trials | Maximum normalized energy drift |
|---|---:|---:|---:|---:|
| RK4 | 32 steps | 32 | 0 | 1.97084e-5 |
| RK4 | 128 steps | 128 | 0 | 3.18762e-6 |
| RK4 | 512 steps | 512 | 0 | 1.35823e-6 |
| RK45 | 1e-6 | 30 | 0 | 2.65060e-5 |
| RK45 | 1e-9 | 44 | 53 | 1.51898e-6 |
| RK45 | 1e-11 | 72 | 92 | 4.61222e-9 |
| RK45 reference | 1e-12 | 95 | 104 | 1.54885e-9 |
| RK45 reference check | 1e-13 | 127 | 139 | 1.43300e-10 |

The energy gate of 1e-7 was **not met** at tolerance 1e-9. Tightening the solver
to 1e-11 meets that unchanged gate. An integrator's local error tolerance is not
a global energy-error guarantee. The finest RK4 drift must be below 1e-5 and
improve over the coarse run; no fourth-order claim is made across P1 jumps.

Endpoint state error is `norm(delta_position) + 3 s * norm(delta_velocity)`
against the 1e-12 fixed-mesh temporal reference. RK4 errors are 8.71e-6 / 1.04e-6 /
5.22e-7 m, RK45 errors at 1e-6 / 1e-9 / 1e-11 are 1.04e-5 / 6.40e-7 / 4.93e-9 m.
The 1e-13 reference differs by 4.98e-10 m (gate below 1e-8 m). These comparisons
isolate temporal behavior on one mesh, not continuum spatial accuracy.

The original ten-trial cap aborted the 1e-12 run at t=0.4671798 s with scaled
error 1.0266, proposed dt=7.82e-6 s and dt_min=3.10e-10 s. The common RK45 trial
budget is now 32; error acceptance and minimum-step settings are unchanged.
The test checks all six position/velocity components are exactly restored before
each retry's first field refresh and verifies accepted/rejected counts and
elapsed time. A separate RK45 unit test forces an unsatisfiable minimum step:
strict mode must still throw after bounded retries, accept no steps and restore
the ensemble. The existing optional forced acceptance at dt_min remains available
but is not used or validated as accurate by this study.

Verification: the crossing test passed 7,399 assertions, both RK45 batch tests
passed 19 assertions, and all 17 selected FieldSolver/SpaceCharge/RK/engine CTest
targets passed after rebuilding. Reproduce the selected regression run with:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 ctest --test-dir build \
  -R 'FieldSolver|SpaceCharge|test_rk|test_simulation_engine' --output-on-failure -j1
```

## Signed two-ion trajectories and energy output (2026-09-27)

The `[energy-output]` fixture uses the 27-node grounded box and two 10 u ions at
`(0.31,0.27,0.21)` and `(0.68,0.62,0.57)` m, with velocities `(0.01,0.02,-0.01)`
and `(-0.01,0.01,0.02)` m/s. Charges are `(+e,+e)` or `(+e,-e)`. Over 0.4 s the
production RK4/stage-refresh path checks `K + U_pair + U_induced` at every step.
Drift is normalized by `K_initial + abs(U_pair_initial) + abs(U_induced_initial)`.

| Charge signs | 2 steps | 4 steps | 8 steps |
|---|---:|---:|---:|
| Equal | 4.06351e-9 | 2.02429e-10 | 1.10131e-11 |
| Opposite | 4.21389e-9 | 3.43538e-10 | 2.39465e-11 |

Each halving must improve drift by at least 8x; the finest must be below 1e-7.
This is a smooth, short two-ion fixture, not a large mixed-sign cloud or a
multi-ion crossing study. Energy evaluation also checks inactive/unborn exclusion,
empty active populations, coincident-source rejection, invalid mass rejection and
recomputation after moving an ion without refreshing forces. Diagnostic calls
must leave cached forces and the update counter unchanged.

`output.space_charge_energy=true` now exposes these components in trajectory
HDF5; see [the output contract](../../../docs/HDF5_OUTPUT_STRUCTURE.md#optional-v12-fem-space-charge-energy-extension).
The portable-project test exercises real config/factory/engine output over more
than 50 snapshots (multiple buffer flushes), independently recalculates kinetic
and pair energies from saved velocities/positions, and checks component sums,
population and row alignment. It also checks disabled output, CLI overrides and
rejection of unsupported/non-boolean/minimal-output requests. Writer-level tests
reject missing, mismatched or nonfinite rows and legacy append calls that would
omit energy from an energy-enabled file. The sums are not general total energy.
All 22 selected config, HDF5/output, integrator, FieldSolver and SpaceCharge CTest
targets passed after rebuilding on 2026-09-27.

## Scope limits and further studies

Local scope-limited acceptance is now complete for implementation `cdee993e`;
see the [release notes](../../../docs/releases/RELEASE_NOTES_v1.2.0.md) for current coverage.
The later eight-ion spatial/temporal, coupled-path and population-change tests
are documented in [release readiness](../spacecharge/RELEASE_READINESS.md).
The historical fixtures above retain their original bounds. The following are
limits or future extensions, not uncompleted gates for the accepted scope:

- Geometry-independent near-boundary resolution requirements and explicit
  accuracy budgets; the historical near-plane 20% gate is not a percent-level accuracy claim.
- Larger clouds, longer-duration crossing trajectories and application-specific
  spatial refinement beyond the accepted eight-ion/population-change fixtures.
  These bounded regressions are not general instrument certification.
- Broader mixed-sign clusters and cancellation sweeps for any future approximate
  Coulomb method; current algebra checks do not validate such an accelerator.
- These tests cover fixed-electrode vacuum P1 only, not floating conductors,
  dielectric interfaces, P2 reaction coupling or large-ensemble performance.
