# Collision models

Ion–neutral interactions determine drift, damping and collisional broadening in
gas-filled instruments. ICARION offers a mobility-based description and several
stochastic scattering models. Select one model in the global `physics` section;
pressure, temperature and gas composition may vary between domains. The
[detailed collision document](../docs/COLLISION_MODELS.md) gives the algorithms,
kinematics and cross-section conventions.

## Choosing the physical description

| Model | Physical description | Required inputs and limitations |
| --- | --- | --- |
| `NoCollisions` | Gas momentum exchange is omitted | Appropriate when gas effects may be neglected |
| `Friction` | Deterministic relaxation toward mobility-based drift | A suitable reduced mobility; no thermal diffusion |
| `Friction` with OU | Local mobility relaxation and thermal velocity fluctuations | Reduced mobility and positive bath temperature; no individual binary events |
| `HSS` | Isotropic elastic hard-sphere scattering | Ion–gas event area and neutral mass; no molecular shape or long-range attraction |
| `GR-HSS` | One elastic impulse at the first contact of rigid atomic sites | Ion/neutral geometries and vdW radii; no rotational propagation or long-range attraction |
| `InteractionPotentialModel` | Momentum kicks from offline classical scattering trajectories | A compatible ion–gas HDF5 table and adequate sampling/coverage |

`HSD` (`HardSphere`) and `Langevin` are unsupported and rejected, including when
OU is disabled. `EHSS` is accepted as a legacy selector alias for GR-HSS.

A measured mobility is useful for a drift baseline under comparable gas and field
conditions. HSS permits stochastic scattering with simple input data. GR-HSS can
examine effects of molecular shape within a rigid hard-sphere approximation.
IPM includes the chosen long-range potential through its offline calculation.
Increasing model detail does not by itself establish more accurate transport.
Compare the intended observables with reference measurements or calculations and
check numerical and statistical convergence.

## Gas and species inputs

The following configuration excerpt selects HSS and specifies a helium bath.
A complete file also needs geometry, fields, ions, simulation and output settings;
see [Configuration](configuration.md).

```json
{
  "physics": {"collision_model": "HSS"},
  "domains": [{
    "name": "drift_region",
    "instrument": "IMS",
    "env": {"pressure_Pa": 2000.0, "temperature_K": 300.0, "gas_species": "He"}
  }],
  "species_database": "species.json"
}
```

Gas number density follows the domain pressure and temperature. Neutral velocities
are sampled from a Maxwell distribution around the local gas flow, with component
standard deviation `sqrt(kB*T/m_neutral)`. The sampled relative speed enters the
collision rate. Neutral particles form a prescribed bath; collisions do not
propagate or deplete a neutral ensemble.

The [species database](species-database.md) supplies mass, charge, reduced mobility
and model-specific scattering inputs. For example:

```json
{
  "species": {
    "H3O+": {
      "mass_amu": 19.02,
      "charge": 1,
      "mobility_cm2Vs": 24.1,
      "CCS_A2": 24.9,
      "CCS_HSS": {"He": 24.9, "N2": 104.0},
      "CCS_reference_gas": "He"
    }
  }
}
```

These illustrative values do not establish accuracy for a new application.
Species cross sections use Å²; `1 Å² = 1e-20 m²`. A mixture component's
`cross_section_m2` uses m² directly.

## Friction and thermal fluctuations

Friction applies `F = -m*gamma*(v-u)`, where **u** is the gas flow and
`gamma = |q|/(m*K)`. The reduced mobility in cm²/(V s) is converted to SI and
scaled as

```text
K = K0_SI * (N0/N) * sqrt(273.15 K/max(T,1 K)),
N0 = 2.6867811e25 m^-3.
```

This is the implemented temperature convention, not a measured mobility function
for arbitrary T or reduced field. A missing positive mobility gives zero
single-gas drag. Mixtures use estimated component mobilities and Blanc's law;
see the [detailed document](../docs/COLLISION_MODELS.md#mobility-based-friction).
Pure friction does not generate collisional diffusion.

To include local thermal fluctuations, use this physics excerpt:

```json
{
  "physics": {
    "collision_model": "Friction",
    "enable_ou_thermalization": true
  }
}
```

One Ornstein–Uhlenbeck update supplies both damping and noise; the separate drag
force is omitted. For a collision interval h,

```text
v_new = u + exp(-gamma*h)*(v_old-u)
        + sqrt((kB*T/m)*[-expm1(-2*gamma*h)]) * normal(0,1).
```

The three normal draws are independent. This is exact for constant local OU
conditions. Conservative motion is integrated first, so fields, gas interfaces
and flow gradients still require timestep checks. On the CPU, temperature and density are selected at the start of the trajectory
step. Flow is evaluated at the accepted position in that domain. Transfer to
another domain is completed after the gas update. Invalid OU parameters fail.
OU is supported only with Friction. HSS, GR-HSS and IPM already exchange thermal
momentum and reject an added OU thermostat. `NoCollisions` also rejects OU.

## HSS cross sections

HSS samples isotropic outgoing relative velocity in the center-of-mass frame.
Each event is elastic. The event rate uses a constant area for the ion–gas pair.
A species `CCS_HSS[gas]` entry takes precedence over a generic area. Without it,
the single-gas path starts from `CCS_A2` and may estimate another gas's area
from `CCS_reference_gas` using additive effective radii. That conversion is a
geometric approximation. In mixtures a positive component `cross_section_m2`
provides an initial area, otherwise the ion's generic area is used; an available
species gas-specific entry still wins, and reference-gas derivation may also
replace the initial area. A mixture without a usable area raises an error;
a single-gas update produces no collision when its area is nonpositive.

The HSS area is not automatically varied with collision energy or temperature.
A measured or calculated transport CCS need not equal a geometric event area.
Supplying that value to HSS is a physical approximation, not a general conversion
between mobility and collision frequency.

## GR-HSS geometry and precomputation

GR-HSS uses a resolved ion geometry and one complete radius set selected through
`physics.gr_hss.vdw_parameter_set`. Monatomic He, Ne, Ar, Kr and Xe are built in.
Molecular neutrals require `physics.gr_hss.neutral_geometries_file`. Atomic contact
distances add the partner vdW radii. Missing or inconsistent geometry is fatal;
legacy `CCS_EHSS` and EHSS sample files are not fallbacks.

The mean projected union area controls event probability. Accepted events sample
configurations conditional on collision and apply one impulse at the earliest
site contact. Neither multiple-contact dynamics nor molecular rotation is
propagated. The model omits long-range attraction and internal excitation.

The online algorithm includes the v1.1.5 uniform roll about the incident relative
velocity. This removes the earlier dependence on the chosen transverse frame and
changes its random sequence. It does not establish quantitative mobility accuracy.

A species `gr_hss_precompute_file` can select a compatible version-2 JSON table.
The runtime uses its mean area for the rate, selects orientations with area
weighting and reconstructs a uniform scattering azimuth. This singular table
input requires exactly one collision-active neutral; mixtures use online geometry.
See the [detailed algorithm](../docs/COLLISION_MODELS.md#gr-hss).

## Interaction-potential tables

`InteractionPotentialModel` samples momentum kicks from classical scattering
trajectories calculated offline. Select the table with the species key
`ipm_samples_file`. It must match the ion and gas and cover the relevant relative
speeds. At most one collision-active mixture component is supported; additional
reaction-only reservoirs are permitted. There is no automatic HSS fallback.

The event probability uses `sigma_event_m2`. The separate `sigma_mt_m2` is a
transport diagnostic. Full CDF tables retain joint three-component momentum kicks
and are the default production representation. Compact `dp_stats` tables retain
moments only and lose correlations, tails and per-event kinematic bounds.

Between stored speeds the runtime randomly selects a neighboring log-speed bin;
the absolute kick belongs to that bin. Outside coverage it uses an end bin and
may warn. Check coverage and convergence in bin density, orientations, impact
sampling and integration accuracy. Accepted trajectories alone enter the tables;
non-asymptotic rejects can bias the distribution. Require zero rejects for strict
production tables.

The v1.1.4 sampling options include scrambled `--orient-grid rqmc`,
`--impact-grid rqmc` and `--common-energy-samples`. All RQMC options and common energy
samples require monatomic neutrals and exclude scan-deflection mode. Shared samples
can smooth comparisons between speeds; neither RQMC nor common random numbers
necessarily improves absolute accuracy. Defaults remain `qmc` orientations and
random impact sampling. Use the [IPM precomputation guide](ipm-precomputation.md)
for potentials, parameters, sampling compatibility, metadata and checkpoints.

## Collision intervals and mixtures

For a collision interval h and instantaneous rate lambda, the event probability
is `1-exp(-lambda*h)`. Each collision interval permits at most one event; it does not
locate a physical collision time inside the trajectory step. For HSS and online
GR-HSS mixtures, rates from separately sampled collision-active components are
summed and the component is selected with weights proportional to its rate.

```json
{
  "physics": {
    "collision_model": "HSS",
    "collision_subcycles_per_step": 4,
    "collision_multi_event_mode": false,
    "collision_max_events_per_step": 16
  }
}
```

The default subcycle count is 1. Multi-event mode defaults to false and, when
enabled, uses at least `collision_max_events_per_step` subintervals (default 16).
That key is a minimum collision subcycle count, not a physical event cap.
Rates and velocities are updated in each collision interval at the accepted
position; deterministic propagation is not repeated between them. The global
step must still resolve acceleration, RF motion, gradients and boundaries.
Reduce both intervals and compare the observable, not just collision counts.

Collision-inactive reaction reservoirs contribute to chemistry but not scattering
or the Friction/OU collision bath. Total pressure must include their partial
pressures. See [Reactions](reactions.md#collision-inactive-reaction-reservoirs).

## Execution, diagnostics and validation limits

GR-HSS and IPM use CPU collision handlers. A GR-HSS GPU request is recorded as a
complete CPU calculation of GR-HSS; HSS scattering is not substituted. GPU builds include an
optional HSS CUDA path. Consult [GPU builds](installation.md#optional-gpu-build) for its experimental scope.
Availability does not establish CPU/GPU equivalence on a particular device.

Detailed [collision output](output-files.md) distinguishes attempts and accepted
events. HSS records the same area as `sigma_event_m2` and `sigma_mt_m2`; GR-HSS
leaves the uncomputed momentum-transfer area as NaN; IPM records both table values.
OU updates are not binary collision counts. Optional `ipm_vrel_log_prefix` and
`ipm_momentum_log_prefix` enable IPM CSV diagnostics.

Historical thermalization results and regression tests are specific to their
source and configuration. Quantitative driven HSS transport and TWIMS convergence
remain unestablished in the investigated release scope. The SE/ME bridge supports
arrival median and active-fraction criteria; its ME mean-energy discrepancy
remains open. Full acceptance of corrected v1.2 is pending. See
[Validation](validation.md) and [the mathematical details](../docs/COLLISION_MODELS.md).
