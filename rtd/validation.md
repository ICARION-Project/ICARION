# Validation

ICARION is checked against analytical solutions, numerical reference calculations,
software regressions and selected instrument comparisons. Each comparison applies
to specified models, inputs and observables. Successful execution does not establish
physical accuracy for every instrument or combination of models.

## What the evidence can establish

A regression test checks whether defined behavior is preserved. An analytical test
compares a numerical result with a known solution. A convergence study examines
changes with mesh size, timestep or statistical sampling. Agreement with another
simulation checks the chosen numerical/model comparison; agreement with experiment
also requires a defensible physical representation of the experiment. These forms
of evidence answer different questions.

The [validation workflow reference](https://github.com/ICARION-Project/ICARION/blob/main/validation/README.md)
owns the case inventory and points to inputs, analysis and numerical criteria.
The [test guide](https://github.com/ICARION-Project/ICARION/blob/main/tests/README.md)
explains software regression discovery. Test counts, generated plots and a completed
workflow are not interchangeable measures of scientific evidence.

<a id="fieldsolver-v12-physical-validation"></a>

## Fields, trajectories and instruments

Electrostatic checks include parallel plates and coaxial fields, comparisons between
finite-difference and finite-element solutions, boundary conditions, field
superposition and trajectory calculations. Tetrahedral P1/P2 tests and independent
reference solvers examine potential and field errors. P1 and P2 here use affine
geometric elements. Raising the potential order does not make curved geometry exact.
Mesh, geometry, Cartesian export/interpolation and trajectory timestep errors need
separate examination. See [FieldSolver](fieldsolver.md) and [P2 FEM](fieldsolver-p2.md).

Native tetrahedral contact tests examine both field support and the stated conductor
geometry. Cartesian field absorption instead stops an ion at a numerical field-domain
failure. It retains the last accepted state and records termination at step start;
it does not locate a physical impact. See [boundaries](boundary-conditions.md).
An external SIMION comparison is specific to its geometry, field artifact, launch
conditions, scoring plane and metrics; it is not universal agreement with SIMION.

Instrument checks include IMS drift, quadrupole/LQIT motion, TOF, FT-ICR, Orbitrap
frequency and supported domain transitions. Some analysis scripts are diagnostic
and some have narrower assumptions than the simulator. The workflow reference
records the applicable observables and known helper limitations.

## Gas collisions and reactions

Thermalization tools examine kinetic moments and speed distributions in an equilibrium
gas. Transport tools compare drift or mixture behavior with specified mobility
relations. Agreement in one equilibrium or low-field case does not establish
precision for strongly driven stochastic motion.

The scientific claim policy retains these limits:

| Area | Supported interpretation of evidence |
| --- | --- |
| HSS | Algorithm/configuration checks and specified legacy drift criteria do not establish general temporal or statistical transport precision. The investigated driven HSS case remains `NOT_ESTABLISHED`. |
| Single-event and multi-event collisions | Approved comparisons concern median arrival and active fraction, with their original uncertainty margins and source bindings. Mean-energy and full physical equivalence remain `NOT_ESTABLISHED`. |
| Traveling-wave transport | The finite-ring/eight-map workflow can be checked. Quantitative timestep/collision convergence for TWIMS remains `NOT_ESTABLISHED`. |
| Direct space charge | Fixed numerical-kernel checks do not certify quantitative transport applicability. That scientific validation remains deferred. |
| FEM electrode response | Experimental P1, vacuum, fixed-Dirichlet coupling has restricted configurations; it is not general P2 electrode response. |
| CUDA | Experimental paths and selected parity tests do not establish universal CPU/GPU equivalence. |

Reaction tools include analytical kinetic comparisons, but a successful run or fitted
curve is not automatically a quantitative physical validation. Criteria and uncertainty
must be explicit. The unchanged
[scientific claim policy](https://github.com/ICARION-Project/ICARION/blob/main/validation/config/scientific_claim_policy.json)
limits claim scope; it cannot turn missing or failed mandatory evidence into a pass.

## Observables and reproducibility

Use [output metadata](output-files.md) to check completion, physical inputs and source/
executable identity. Record configuration, databases, mesh/field artifacts, seed,
compiler/options and analysis version. A seed alone is insufficient.

Numeric species histories use their accompanying complete species pool. Shared readers
also support specified historical string histories. A recorded death includes time
zero; a negative death time means no recorded death. Explicit final lifecycle records
and reconstructed activity have different roles. Analysis quantities can use different
cohorts: a sampled plane arrival, an interpolated crossing bracket, geometric occupancy,
active population and recorded termination are not interchangeable. See
[analysis](analysis.md) before comparing results.

Published results retain their original source, model and observable scope. Focused
regressions do not establish complete acceptance of a changed source tree. Scientific
and documentation comparisons require their stated strict criteria and complete
supporting evidence.
