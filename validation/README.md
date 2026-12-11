# Scientific validation workflows

This tree contains simulation runners, analytical comparisons, diagnostic analyses
and retained results. [Software regression tests](../tests/README.md) serve a related
purpose. Neither a script name containing “validate” nor exit status zero establishes
physical validation without its case coverage, reference, observable and criteria.
The [introductory page](../rtd/validation.md) explains these distinctions.

## Choose a case and its evidence

The table identifies implemented workflow families and the source that owns their
criteria. It does not report a new campaign pass. Individual configurations are in
`configs/`; generators and some legacy configurations also exist in `scripts/`.
Generated and historical inputs are not automatically compatible with current models.

| Question / workflow | Inputs, reference and observable | Criteria and scope owner |
| --- | --- | --- |
| Equilibrium thermalization and collision comparisons | Thermalization generator/configs; specified species, gas temperature/pressure and collision model. Kinetic temperature in K, speed moments in m/s, Maxwell–Boltzmann comparisons and optional statistical fits. | `scripts/thermalization/analyze_thermalization_complete.py` reports finite diagnostic moments and quality bands; its case report does not assign physical PASS. Its uncentered kinetic moment assumes an equilibrium gas without drift. |
| Friction with OU | `scripts/physics/validate_ou_comparison.py`; gas temperature reference, final temperature in K. | Positive Friction+OU case retains <=20% temperature error. Unsupported combinations have explicit rejection contracts; rejection is not a positive physical comparison. |
| Gas-flow and combined drift | `validate_gas_flow_transport.py`, `validate_combined_drift.py`; generated cases compare velocity in m/s to the selected gas/mobility relation. | Existing 30% error criterion and the original reduced-field selection remain unchanged. Figure guide lines are not the numerical gate. Agreement is scoped to the original cases. |
| Mixture mobility and thermalization | `validate_gas_mixture_mobility.py`, `validate_mixture_thermalization.py`; He/N2 mixtures, Blanc relation or gas-temperature reference. | Existing strict <10% errors; complete expected mixture coverage and valid finite outputs are required. No general driven-HSS precision claim follows. |
| GR-HSS and IPM | Geometry-resolved collision tests and `validate_ipm.py`; species geometries, sample tables and precompute executable. | CTests check geometry/sampling/kinematics; IPM Gate A–D checks tests, newly generated sample contracts, execution and finite observables. These are not independent experimental mobility validation. EHSS names can be compatibility labels. |
| Reaction kinetics | `configs/physics/reactions/` and `validate_reaction_kinetics.py`; equilibrium, dynamic equilibrium, first-order, competing, sequential and Arrhenius scenarios. Counts, fractions and rates in s^-1 or the model's declared units. | `analyze_reactions.py` supplies analytical comparisons and fits; the runner separates execution and diagnostic analysis. No new physical tolerance is inferred from plot generation. |
| SE/ME collision integration | `validate_multi_event_mode.py`; paired HSS drift and timestep ladder. Detector first-passage brackets/median in s, active fraction, collision events/substeps. | Legacy envelope and convergence defaults remain in the runner. The separately approved fine-reference report uses `scoped_collision_report.py` and its bound margins; mean-energy equivalence remains unestablished. |
| TIMS | `validate_tims_elution.py`; generated ramp, gas flow and three mobility references. Death-time-based order/separation and theoretical time in s. | Elution presence/order are primary; separation >=5 pooled sigma and <=30% theory error are secondary warning comparisons. Positive death is used as an elution proxy, including wall loss; zero-time terminations are counted separately. |
| TWIMS | `validate_twims_fieldsolver_example.py`; generated finite rings, eight field maps, analytical RF overlay and collisional trajectory. | Workflow/input/map/scaling checks, not quantitative temporal/collision convergence. The claim policy keeps quantitative transport `NOT_ESTABLISHED`. |
| IMS, RF quadrupole and LQIT | Instrument configurations/generators, IMS drift and Mathieu/secular-motion comparisons. Velocity in m/s, stability/occupancy and frequencies in Hz. | Selected analytical CTests and instrument analyzers. Geometric confinement is not lifecycle survival; quick drift filters and fixed species approximations limit interpretation. |
| Orbitrap, TOF, FT-ICR and transitions | Instrument suite configurations; analytical frequency/mass scaling or flight time, plus domain-transition CTests. | Use the actual suite-selected analyzers in `scripts/run_instrument_analysis.sh`. Scalar diagnostic labels are not a complete uncertainty/convergence study. |
| Numerical integrators | RK4/RK45/Boris tests, adaptive clocks, waveform switching, endpoint and batch regressions in `tests/integrator/` and `tests/integration/`. | Known solutions, state/time contracts and convergence assertions in the tests. Passing a regression is not accuracy at an arbitrary timestep. |
| Electrostatic analytical/backend comparisons | `scripts/fieldsolver/run_fieldsolver_v12_smoke.py`, campaign and physical runner; plate/coaxial solutions, rotational FD/FEM, imported tet mesh and independent scikit-fem reference. | Shared `fieldsolver_validation.py` and `fieldsolver/physical_validation_thresholds.json`; see the case map below. |
| Geometry/mesh/export/interpolation | Geometry-build/E2E, P1/P2, spherical and external Elmer workflows; sampled potential V and field V/m, normalized errors, flux/charge and convergence. | Geometry E2E retains 2e-2 absolute component limits. Affine geometry, mesh and Cartesian sampling errors remain distinct. Supplement policies and study thresholds are separate owners. |
| Native fields and conductor contact | `tests/physics/fieldsolver/`, provider tests, `RingContacts`, `NativeTetFieldWorkflow`; native artifact and stated conductor geometry. | Exact connected-segment support is a computational contract, not exact physical geometry. Mesh/timestep/contact criteria remain mandatory. |
| Cartesian field absorption | `AbsorbRk4Endpoint` and RK4/provider tests; synthetic field maps with valid stages and unsupported endpoint or mask. | Last accepted position/velocity, step-start death, termination codes and unaffected ions are checked; invalid starts/data must remain errors. No impact localization. |
| Space charge and FEM response | Direct/grid/factory/stage-refresh tests; Full-only experimental FEM response with matched electrode/mesh provenance. Fields and energies with declared units. | Analytical/kernel/coupling tests retain their existing criteria. Quantitative Direct transport and paired 15k/50k boundary-undefined diagnostics remain deferred; no backend substitution. |
| External SIMION comparison | Separately retained geometry, launch distribution, P2 map, reference trajectories and scoring-plane data. | Original per-ion/aggregate comparison criteria and artifact identities are required. Reference inputs are not supplied by a generic source checkout; do not infer a new comparison from an example run. |
| Diffusion and performance | Einstein/MSD diagnostic or CPU timing/memory studies. | A diffusion runner exists, but its diagnostic output does not establish a quantitative validation gate. Timing does not establish physical accuracy or large-N SC validity. |

The FieldSolver physical runner's case IDs are PV-01 plates, PV-02 coaxial,
PV-03 rotational FD/FEM, PV-04 rotational/3D FEM, PV-05 nonzero Neumann,
PV-06 floating charge, PV-07 superposition, PV-08 refinement, PV-09 independent
reference and PV-10 runtime trajectory comparison. Exact metric limits, units,
normalizations and gated/diagnostic flags belong to
[`physical_validation_thresholds.json`](https://github.com/ICARION-Project/ICARION/blob/main/validation/fieldsolver/physical_validation_thresholds.json).
The broad smoke/campaign policy is a different file:
[`fieldsolver_validation.py`](https://github.com/ICARION-Project/ICARION/blob/main/validation/scripts/fieldsolver/fieldsolver_validation.py).
Do not interchange those thresholds or enlarge `--threshold-scale` for acceptance.

The approved fine SE/ME report uses the 0.0078125 ns single-event reference and
compares uncertainty intervals, not only point estimates. Its median margin is
0.02 times the bound reference median and its active-fraction margin is 0.05
absolute. The recommended reviewed ME configuration is 4 ns with cap 512. These
settings and margins belong to the hash-bound study; they do not redefine the
legacy runner's separate envelope or make mean-energy equivalence established.

## Run a selected workflow

Use a complete source checkout, a matching built executable and the relevant Python
requirements. [Packaging requirements](../docs/PACKAGING.md#build-requirements)
separate analysis, Gmsh geometry and independent field-reference dependencies.
Field solving/native FEM needs Full. Some standalone validators also require built
test or precompute executables; see [script interfaces](scripts/README.md).

From the source root, first inspect the available interfaces:

```bash
bash validation/scripts/run_physics_suite.sh --list
bash validation/scripts/run_instrument_suite.sh --list
bash validation/scripts/run_physics_analysis.sh --help
```

A selected execution template is:

```bash
bash validation/scripts/run_physics_suite.sh --icarion-bin "$PWD/build/src/icarion_main" --config-jobs 1 --run-dir /tmp/icarion-physics-check gas_flow
ICARION_VALIDATION_RUN_DIR=/tmp/icarion-physics-check bash validation/scripts/run_physics_analysis.sh --results-root /tmp/icarion-physics-check/results transport
```

Use a fresh destination. The first command performs simulations, not a cheap
installation check. `transport` analysis can inspect available transport/drift outputs;
confirm the expected case list and the returned summaries, rather than assuming it
executed every physics group. Use explicit target selection and adequate statistical
sampling for the intended comparison. Avoid the all-suite umbrella as a first check.
For instruments, the equivalent runner uses `--binary`, not `--icarion-bin`.

Runners generally execute simulations from the repository root and export
`ICARION_VALIDATION_RUN_DIR` for participating tools. Per-run folders contain logs,
results and figures, but individual subdirectories vary by runner. Some legacy
analyzers use fixed relative paths. Do not assume every standalone script supports
arbitrary working directories, `--help`, or a common output-root flag.

## Read results and retain their identity

Preserve exact effective configuration, databases, geometry/mesh/field/precompute
artifacts, executable hash, source identity, dependency/compiler settings, seed and
analysis code. Keep logs, process receipts, original HDF5 and derived metrics together.
A readable trajectory or `ICARION_RESULT` line is not a replacement for successful
completion metadata and complete expected case coverage. Expected rejections require
the intended error and absence of a successful output, not merely a nonzero process.

Shared species decoding is in `analysis/trajectory.py`; validation's HDF5 helper
delegates to it. Numeric IDs require their group-local complete pool. Filtered species
metadata must not be used as the index map. Historical string histories are supported
explicitly. Shared lifecycle predicates count death at zero and use birth-inclusive,
death-exclusive reconstructed activity, with negative death meaning no recorded death.
Not every older analyzer uses these helpers; inspect the observable and its cohort.

A sampled first frame beyond a detector differs from an interpolated crossing
bracket. The SE/ME detector calculation uses its stated cylinder, injection and per-ion
clock assumptions; it is not a universal exact impact solver. Geometric occupancy,
stored species populations and death-based loss counts answer different questions.
Reaction counts do not automatically remove dead ions or follow a time-dependent mass.
Thermal kinetic moments are not automatically corrected for drift.

## Termination and elution-proxy populations

The TIMS analyzer reports all recorded terminations, including zero, separately from
ions with no recorded death. Absence of a recorded death alone does not certify
final activity or birth. Zero-time terminations have their own count.

The existing timing statistics and scientific gates retain strictly positive death
times as an elution proxy. The compatibility keys `n_eluted` and `n_not_eluted`
mean the positive-proxy population and its complement; they are not terminated and
surviving population counts. The new `n_terminated`, `n_no_recorded_death` and
`n_zero_time_terminated` fields state the lifecycle accounting explicitly. Zero-time
terminations do not enter the positive-time proxy or its gate statistics.

Positive death can include wall loss and is not proof of detector crossing. No
detector-crossing method is applied here. Order/presence criteria, the separation
comparison and the theory comparison retain their existing proxy definition and
numerical criteria. Detector-based TIMS analysis needs separately defined acceptance,
cohorts and timing conventions before it can replace that proxy.

The suite-selected Orbitrap analyzer is `analyze_orbitrap_frequency.py` (singular).
The standalone plural helper uses the shared decoded species labels and name-based
mass metadata; equivalent string and numeric/pool histories select the same ions.
Its existing mean-trajectory FFT and sampled zero-crossing estimates remain distinct
from the singular analyzer's processing.

## Evidence and scientific scope

[`published/`](https://github.com/ICARION-Project/ICARION/blob/main/validation/published/README.md) contains selected historical bundles, not all raw
inputs needed for every comparison. Reports retain the source/model/version they
actually tested. Some references, including external SIMION and reviewed fine SE/ME
studies, need separately retained artifacts. If they are unavailable, record missing
evidence; do not recreate a PASS from prose or a similarly named configuration.

The [scientific claim policy](https://github.com/ICARION-Project/ICARION/blob/main/validation/config/scientific_claim_policy.json) separates implemented,
numerically verified, physically validated, unestablished and deferred states.
Verification of claim entitlement follows the unchanged mandatory owner gates; it
cannot waive failed or missing evidence. HSS transport precision, TWIMS convergence,
Direct quantitative applicability and CPU/GPU equivalence retain their declared limits.
A reviewed source-equivalence bridge is required before transferring the scoped
SE/ME result to changed source. Keep its original fine reference and mean-energy
limitation; the older 1 ns result remains historical evidence.

A completed workflow, a numerical regression and experimental validation require
different evidence. Keep historical results with their actual source/model scope.
For archiving compact outputs, see [publishing validation bundles](https://github.com/ICARION-Project/ICARION/blob/main/validation/PUBLISHING.md).
