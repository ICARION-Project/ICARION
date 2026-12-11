# Architecture

An ion trajectory depends on the electric and magnetic fields, the surrounding
gas, ion properties and the selected numerical method. ICARION reads these inputs,
advances an ensemble of ions and writes the result for analysis. Its components
separate field preparation, trajectory calculation and interpretation of the
output.

## From physical input to trajectories

The [configuration](configuration.md) describes instrument domains, fields, gas
conditions, initial ions, simulation duration and output. Species data provide
properties used by the chosen models. Reaction calculations also need compatible
reaction data. The program resolves the selected databases, calculates derived
settings and checks supported combinations before starting the simulation.
A schema check is useful, but it does not replace these runtime checks.

Fields can come from instrument-specific analytical approximations or existing
field artifacts. The standalone [FieldSolver](fieldsolver.md) calculates fields
from supported geometries and boundary conditions. Mesh construction may use the
Python Geometry Builder and Gmsh. Full builds provide these field-solving features;
Core-only can run supported analytical and external Cartesian-map calculations.
A new field solve is unnecessary when an appropriate verified artifact exists.

During a trajectory calculation, the numerical integrator advances position and
velocity using the selected forces. Collision models exchange momentum with the
gas. Reaction models can change ion species and properties. Space charge adds the
field produced by the ion population when explicitly enabled. These models make
different approximations and cannot be combined arbitrarily. Consult
[collisions](collision-models.md), [reactions](reactions.md) and
[space charge](space-charge.md) for their physical meanings and restrictions.

## Domains, steps and ion loss

The simulation engine coordinates births, domain assignment, integration,
collisions, reactions and output. Particle storage contains position, velocity,
species, clocks and lifecycle flags. The domain manager supplies geometry and
handles supported transitions and boundaries. The technical
[architecture reference](https://github.com/ICARION-Project/ICARION/blob/main/docs/ARCHITECTURE.md) gives the actual module interfaces
and execution order.

A physical boundary and the edge of numerical field support are different.
Cartesian field absorption terminates a supported RK4 trajectory when a trial
stage or its calculated endpoint cannot be sampled. It keeps the last accepted
state and records termination at step start; it does not locate the crossing.
Native tetrahedral physical-contact calculations use a separate geometry/support
contract. Neither mechanism removes the need to examine mesh and timestep errors.
Production reflection modes are unsupported. See [boundaries](boundary-conditions.md).

## From output to a scientific result

The output manager samples trajectories and writes HDF5 data with configuration,
model and provenance information. Check successful completion before interpreting
[output files](output-files.md). Full histories and minimal output support different
analyses. A numeric species index is interpreted through its accompanying species
pool; death times and explicit final lifecycle records determine population status.

[Analysis tools](analysis.md) calculate observables such as arrival distributions,
spectra and trajectory summaries. They share species readers and lifecycle helpers,
but their observables can use different cohorts and sampling definitions. A sampled
plane arrival, geometric occupancy and survival probability are not interchangeable.
Choose the quantity and conventions appropriate to the experiment.

## Numerical scope and reproducibility

RK4, adaptive RK45 and Boris serve different numerical purposes. Field interpolation,
mesh resolution, timestep and stochastic sampling all contribute errors. Recognized
field discontinuities and electrode-response space charge have restricted execution
paths. [Validation](validation.md) compares specified models and configurations;
a passing regression does not establish accuracy for every instrument.

CPU execution can use OpenMP in eligible paths. CUDA support is experimental and
has separate dispatch restrictions and CPU fallbacks. Enabling it does not establish
CPU/GPU equivalence. Record effective inputs, artifacts, random seed, source and
executable identities, build settings and analysis definitions. A seed or metadata
record alone is not proof of reproducibility.

Developers can continue with the [component reference](https://github.com/ICARION-Project/ICARION/blob/main/docs/ARCHITECTURE.md),
[developer guide](https://github.com/ICARION-Project/ICARION/blob/main/docs/DEVELOPERS_GUIDE.md) and [contributing page](contributing.md).
