# Reactions

ICARION can model stochastic conversion of one ion species into another during a trajectory simulation. Reactions are configured through a reaction database and enabled in the simulation config.

Use reactions when you want to simulate processes such as:

- first-order ion decay or fragmentation,
- pseudo-first-order ion-neutral reactions,
- bimolecular ion-molecule reactions with explicit neutral concentration,
- competing reaction channels,
- simple reaction chains.

---

## Enable reactions in a config

A reaction run needs three things:

1. a species database containing all reactants and products, (see [species database](species-database.md))
2. a reaction database defining possible channels,
3. `physics.enable_reactions = true`.

```json
{
  "species_database": "data/species_database_v1.json",
  "reaction_database": "data/reactions_database_v1.json",
  "physics": {
    "collision_model": "HSS",
    "enable_reactions": true
  }
}
```

The species IDs used in the reaction database must exactly match the IDs in the species database.

---

## Minimal reaction database

A reaction database contains a `reactions` array:

```json
{
  "reactions": [
    {
      "id": "h3o_to_pentanal_first_order",
      "reactant": "H3O+",
      "product": "PentanalH+",
      "rate_constant": 1200.0
    }
  ]
}
```

With no `order` term, the rate constant is interpreted as a first-order rate in `s^-1`.

The probability for one ion to react during one time step is:

```text
P = 1 - exp(-k_eff * dt)
```

For small probabilities this is approximately `P ≈ k_eff * dt`.

The resulting species change can be analyzed from the HDF5 output files. See also [Output files](output-files.md) and [analysis](analysis.md).

---

## Worked example: first-order conversion

### `species_reaction_demo.json`

```json
{
  "species": {
    "H3O+": {
      "name": "Hydronium ion",
      "mass_amu": 19.02,
      "charge": 1,
      "CCS_A2": 24.9,
      "mobility_cm2Vs": 24.1
    },
    "PentanalH+": {
      "name": "Pentanal protonated",
      "mass_amu": 87.0,
      "charge": 1,
      "CCS_A2": 53.7,
      "mobility_cm2Vs": 10.25
    }
  }
}
```

### `reactions_first_order.json`

```json
{
  "reactions": [
    {
      "id": "h3o_to_pentanal_first_order",
      "reactant": "H3O+",
      "product": "PentanalH+",
      "rate_constant": 1200.0,
      "description": "Example first-order conversion"
    }
  ]
}
```

### Simulation config excerpt

The following is an excerpt and not a complete runnable configuration. A full
simulation file also needs at least an `output` section and one `domains` entry;
see [Configuration files](configuration.md).

```json
{
  "species_database": "species_reaction_demo.json",
  "reaction_database": "reactions_first_order.json",
  "simulation": {
    "total_time_s": 0.002,
    "dt_s": 1e-7,
    "integrator": "RK4",
    "write_interval": 100,
    "rng_seed": 7
  },
  "physics": {
    "collision_model": "NoCollisions",
    "enable_reactions": true
  },
  "ions": {
    "species": [
      {
        "id": "H3O+",
        "count": 10000,
        "position": {
          "type": "point",
          "center": [0.0, 0.0, 0.0]
        },
        "velocity": {
          "type": "fixed",
          "value": [0.0, 0.0, 0.0]
        }
      }
    ]
  }
}
```

For a pure first-order conversion, the expected remaining reactant fraction is:

```text
N_reactant(t) / N0 = exp(-k * t)
```

For `k = 1200 s^-1` and `t = 0.002 s`, the expected remaining fraction is about `exp(-2.4) ≈ 0.091`.

---

## Bimolecular / pseudo-first-order reactions

To model an ion reacting with a neutral concentration, add an `order` term.

```json
{
  "reactions": [
    {
      "id": "h3o_plus_pentanal",
      "reactant": "H3O+",
      "product": "PentanalH+",
      "rate_constant": 3.0e-15,
      "order": [
        {
          "species": "Pentanal",
          "exponent": 1,
          "concentration_m3": 1.0e18
        }
      ]
    }
  ]
}
```

Here:

```text
k_eff = k * [Pentanal]
```

If `k = 3.0e-15 m^3/s` and `[Pentanal] = 1.0e18 m^-3`, then:

```text
k_eff = 3000 s^-1
```

The ion then reacts stochastically with that effective first-order rate.

---

## Buffer gas fallback concentration

For pseudo-first-order reactions using the configured buffer gas density, an order term can use the neutral/buffer gas fallback convention:

```json
{
  "id": "buffer_gas_channel",
  "reactant": "H3O+",
  "product": "PentanalH+",
  "rate_constant": 1.0e-16,
  "order": [
    {
      "species": "neutral",
      "exponent": 1,
      "concentration_m3": -1
    }
  ]
}
```

In that case ICARION uses the gas density implied by the domain environment. This is useful for generic buffer gas processes, but explicit concentrations are usually clearer and more relevant.

`species: "neutral"` is only a non-equilibrium buffer gas fallback. For
equilibrium-linked reactions, use an explicit neutral species such as `"N2"` or
`"H2O"` when that neutral participates in the thermodynamic balance, or use
`"M"` only for a third-body placeholder that cancels from the population
equilibrium.

---


## Rate laws and units

For bath temperature T, the supported coefficients are

```text
Constant:           k(T) = A
Arrhenius:          k(T) = A exp(-Ea/(kB*T))
ModifiedArrhenius:  k(T) = A (T/Tref)^b exp(-Ea/(kB*T)).
```

`rate_constant` supplies A, `temperature_exponent` supplies b and
`reference_temperature_K` supplies Tref (default 300 K). The default rate model
is `Constant`; activation energy defaults to zero and is supplied in eV.
The implemented Arrhenius exponential is set to zero below an exponent of -50.
These rates use gas temperature, not instantaneous ion kinetic energy or a
collision-by-collision reaction cross section.

Concentration terms give
`k_eff = k(T) * product_j n_j^a_j` in s⁻¹. Each exponent is 0, 1 or 2. If their
sum is a, the coefficient has units m^(3a)/s: s⁻¹ with no concentration terms,
m³/s with one factor of density, and m⁶/s with two. Concentrations use m⁻³.
An explicit nonnegative concentration takes precedence; zero disables that
contribution. The sentinel -1 (also the omitted default) requests the configured
bath concentration. Named partners use reaction-active mixture components or the
matching pure gas; an unavailable named concentration is zero. `M` and `neutral`
use total domain number density. Other negative concentrations are rejected.

## Numerical event timing and particle state

For competing channels with effective rates k_i, ICARION calculates
`k_total = sum_i k_i`, accepts an event with `1-exp(-k_total*h)`, then selects
channel i with weight `k_i/k_total`. It permits at most one reaction per ion per
accepted trajectory interval h. This is a finite-step bath-kinetics model;
it does not locate a reaction time within the interval. Nonfinite or negative
computed channel rates are warned about and clamped to zero.

The CPU sequence is deterministic propagation, collision updates, reaction
update, then finalization of domain membership and time. The reaction uses the
step's selected domain bath and the ion's accepted elapsed interval. Collision
subcycles do not subcycle reactions. Consecutive reactions and return conversions
can occur in later trajectory steps; they are not resolved as multiple events
within one update. Reduce the timestep and check population and trajectory
observables, especially for fast competing channels or domain interfaces.

An event replaces the ion species and reads the product mass, charge, generic
CCS and mobility from the species database. Position and velocity are retained.
Kinetic energy can therefore change with product mass without an explicit
enthalpy or recoil calculation. The model does not resolve reaction potential
surfaces, neutral depletion, neutral-product trajectories, multiple charged
fragments or energy partitioning. Product IDs must exist in the database and
in the prepared species pool.

Reactions may be combined with the configured gas model, or used with
`NoCollisions` for a population-kinetics example. Absorbing FieldArray and native
localized-contact modes exclude reactions. Discontinuous square-wave schedules
also have restrictions; see [Waveform time integration](waveform-time-integration.md).
The CPU stochastic handler defines the behavior described here. GPU builds
include a separate optional batch reaction implementation and CPU fallback;
hardware parity and equilibrium-linked behavior must not be inferred from
CPU tests. See [GPU builds](installation.md#optional-gpu-build).

## Temperature-dependent rates

The reaction database supports constant, Arrhenius, and modified Arrhenius forms.

### Constant

```json
{
  "id": "constant_example",
  "reactant": "H3O+",
  "product": "PentanalH+",
  "rate_constant": 1200.0,
  "rate_model": "Constant"
}
```

### Arrhenius

```json
{
  "id": "arrhenius_example",
  "reactant": "H3O+",
  "product": "PentanalH+",
  "rate_constant": 200000.0,
  "rate_model": "Arrhenius",
  "activation_energy_eV": 0.08
}
```

### Modified Arrhenius

```json
{
  "id": "modified_arrhenius_example",
  "reactant": "H3O+",
  "product": "H3O+_cluster",
  "rate_constant": 2.0e-9,
  "rate_model": "ModifiedArrhenius",
  "temperature_exponent": -0.5,
  "reference_temperature_K": 300.0,
  "activation_energy_eV": 0.0,
  "order": [
    {
      "species": "H2O",
      "exponent": 1,
      "concentration_m3": 1.0e20
    }
  ]
}
```

Make sure all product species, including cluster products such as `H3O+_cluster`, are also present in the species database.

For validation of these rate constant implementations, see [validation](validation.md).

---

## Equilibrium-linked reverse reactions

Forward reactions can optionally carry thermochemistry metadata so ICARION can
generate the corresponding dynamic reverse channel:

```json
{
  "id": "cluster_forward",
  "reactant": "H3O+",
  "product": "H3O+_cluster",
  "rate_constant": 2.0e-15,
  "rate_model": "Constant",
  "order": [
    {
      "species": "H2O",
      "exponent": 1,
      "concentration_m3": 1.0e20
    }
  ],
  "equilibrium": true,
  "delta_r_H_J_mol": -42000.0,
  "delta_r_S_J_molK": -95.0
}
```

When `equilibrium` is true and both `delta_r_H_J_mol` and
`delta_r_S_J_molK` are present, the loader adds a reverse reaction with ID
`<forward_id>__reverse` unless an explicit reverse channel already exists. At
runtime the reverse effective rate is evaluated from the linked forward rate and
the temperature-dependent equilibrium constant.

The v1.1 equilibrium model has a narrow scope. It represents bath kinetics
population balance for single ion species conversion,
`A+ + nX -> B+ + products`, with optional third-body placeholder `M`. Neutral
products are not explicit state variables. The concentration order terms are
therefore also interpreted as the thermodynamic neutral partners in the
equilibrium expression. This is suitable for simple cluster
association/dissociation and isomerization-style balances, but not for a general
exchange such as `A+ + X <-> B+ + Y` where the activity or concentration of `Y`
must enter the reverse direction. If kinetic order and elementary
stoichiometry differ, for example in empirical falloff models, use explicit
forward and reverse rates instead of `equilibrium=true`.

The equilibrium constant is treated as a dimensionless `K_p` referenced to
standard pressure `p0 = 1 bar`. `delta_r_H_J_mol` and `delta_r_S_J_molK` are
interpreted as temperature-independent standard reaction enthalpy and entropy
over the simulated temperature range.

Reaction events update species, mass, charge, CCS, and mobility, but keep the
ion position and velocity unchanged. Thus equilibrium-linked reactions enforce
chemical population ratios only; they do not implement microscopic detailed
balance in full phase space, reaction enthalpy release, neutral recoil, or
product energy partitioning.

For the supported association convention, with explicit neutral partners X_j,

```text
Kp(T) = exp[-(delta_r_H-T*delta_r_S)/(R*T)],
p_j = n_j*kB*T,                 p0 = 1e5 Pa,
k_reverse_eff = k_forward_eff / [Kp * product_j (p_j/p0)^a_j].
```

The third-body placeholder `M` is omitted from the pressure product. The loader
rejects generic `neutral` for equilibrium linkage. Use named partners when they
enter the thermodynamic balance. Invalid equilibrium ratios disable the reverse
rate with a warning; zero or absent partner concentrations need special care.
The linkage enforces the stated population convention, not a general chemical
mechanism with arbitrary neutral stoichiometry.

The SI fields above are the preferred form. Legacy `delta_r_H_kcalmol` and
`delta_r_S_cal_molK` keys are still accepted and converted by the loader, but
new reaction databases should use SI units.

---

## Competing channels

Multiple reactions can share the same reactant:

```json
{
  "reactions": [
    {
      "id": "channel_a",
      "reactant": "H3O+",
      "product": "PentanalH+",
      "rate_constant": 1000.0
    },
    {
      "id": "channel_b",
      "reactant": "H3O+",
      "product": "CaffeineH+",
      "rate_constant": 500.0
    }
  ]
}
```

The total reaction probability is determined from the sum of effective channel
rates. If a reaction occurs, ICARION randomly selects one channel with weights
proportional to the effective rates, i.e. `P(channel i) = k_eff,i / k_total`.

For the example above, channel A should occur about twice as often as channel B, ignoring statistical noise.

---

## Checking reaction configurations

Before running a large reaction simulation:

- Run `icarion --dry-run config.json`.
- Check that `physics.enable_reactions` is `true`.
- Check that `reaction_database` points to the intended file.
- Check that every `reactant` and `product` exists in the species database.
- Check rate constant units: `s^-1` for first-order, `m^3/s` for one concentration term, `m^6/s` for two concentration factors.
- Start with a simple one channel reaction and compare to `exp(-k_eff t)`.
- Use a fixed `rng_seed` for reproducible debugging.

---

## Common mistakes

| Symptom | Likely cause |
|---|---|
| No species conversion | `enable_reactions` is false or reaction database not loaded. |
| Dry-run fails | Reactant/product missing from species database. |
| Reaction too fast | `rate_constant` entered in wrong units, or concentration too high. |
| Reaction too slow | Missing concentration term or wrong order. |
| Product has wrong transport behavior | Product species lacks CCS/mobility values. |


## Collision-inactive reaction reservoirs

Use a mixture component with both flags explicitly set:
`participates_in_collisions=false`, `participates_in_reactions=true`.
Its mole fraction and the configured **total** pressure (including reservoir
partial pressures) define `n_i = x_i*P_total/(k_B*T)`. Fractions in reservoir mixtures
must sum to one within floating-point roundoff. The reservoir must be a known
neutral species used by the loaded concentration-dependent mechanism; a second
explicit concentration in that reaction term is rejected. An enabled reaction
mechanism is required. No collision mass, radius or helium substitute is assigned.

The existing `examples/reactions/reaction_demo.json` uses 199.8 Pa of collision-active
He and 0.2 Pa of Pentanal at 300 K. The Pentanal concentration enters chemistry, while
only He enters ion-neutral sampling and the Friction/OU collision-bath density.
Chemical `M`/`neutral` placeholders still use total number density. Reservoirs are
prescribed baths, not dynamically depleted neutral ensembles. The full contract
and HDF5 fields are described in [the configuration guide](../docs/CONFIG_GUIDE.md), “Pure reaction reservoirs
and pressure accounting”.


## Output and reaction statistics

Trajectory output stores sampled species indices and the species pool, so saved
states can be used to estimate conversion and population histories. The saved
interval can miss a conversion and subsequent return between samples. Initial
ion metadata alone do not describe the evolving composition.
`/metadata/reactions` contains the retained reaction definitions; embedded input
files and hashes support reproducibility. These records are not a complete list
of reaction events or their individual times. See [Output files](output-files.md)
and [Analysis](analysis.md).

CPU reaction and failed-lookup counters accumulate correctly in serial and
OpenMP execution. The correction preserves reaction probabilities, random-number
consumption and particle-state updates. Reaction counters include reactions processed by the CPU handler, including CPU
fallback calls, but do not include reactions processed by the CUDA batch
implementation. GPU hardware qualification and CPU/GPU equivalence are not implied. Sampled species populations remain subject
to the output interval and stochastic sampling error; aggregate counters do not
supply a complete history of individual reaction events.

Rate-law and loader tests verify specified algorithms and input contracts.
Application-specific chemical rates, transport coupling and numerical convergence
still require validation. Full acceptance of the corrected v1.2 source is pending.
