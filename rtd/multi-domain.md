# Multi-domain simulations

A simulation can combine instrument regions with different geometry, electric
fields and gas conditions. For example, an IMS drift region can precede a
lower-pressure quadrupole guide without exporting and restarting the ion cloud.
Domains are listed in the configuration's `domains` array.

## What can vary between domains?

Each domain supplies its instrument type, geometry, fields and environment.
Pressure, temperature, gas species or mixture, and supported gas-flow profiles
can differ. Field maps still use global coordinates; assigning one to a domain
does not transform the map. Some analytical models have their own coordinate
conventions; see [Fields and waveforms](fields-waveforms.md).

The production integrator is selected by `simulation.integrator` for the run.
The collision-model selection under `physics.collision_model`, reaction enable
flag and space-charge choice are also global. A parsed domain `integrator`
value is not a switch between independent integration strategies during
propagation. Do not select HSS for one region and NoCollisions for another in
the same run; use the supported pressure/gas settings with one collision model.

## Domain lookup and transfer

Before integration, the engine finds a containing domain for each active,
born ion and records that region's field and environment. Ions outside all
domains are deactivated. After the accepted step, it checks the endpoint again
and updates the ion's domain and cached gas properties when the region changes.

The general transfer path does not divide a step at the exact interface.
Forces are evaluated through the pre-step domain's registry during that step;
collisions and reactions use that same pre-step domain and the accepted elapsed
time. The new domain applies on subsequent propagation. Use a sufficiently
small timestep at abrupt changes in gas or field conditions and test the
observables for convergence.

For successive axial regions, a forward bridge can assign the next array entry
when an endpoint passes the current region's downstream z limit. A shared-end
handoff also uses an axial tolerance and the exit aperture (or radius when the
aperture is not specified). The forward bridge is not a general geometric
intersection or connectivity proof: it does not require the endpoint to be
contained in the next region. The next pre-step lookup checks containment
again. Arrange consecutive axial domains consistently and avoid gaps, overlaps
and skipped narrow regions. Arbitrary rotated networks are not implied by this
handoff.

Keep overlapping domains out of quantitative configurations unless lookup
ownership has been verified explicitly. There is no physical mixing or smooth
field blending at an overlap simply because two regions contain a point.

## Example: IMS followed by a quadrupole

This fragment gives only the two domains. A runnable simulation also needs ion
initialization, simulation/physics settings and the species database. Coordinates
are metres, voltages volts, pressure pascals, temperature kelvin and frequency Hz.
The second domain begins at z = 0.06 m, where the first ends.

```json
{
  "domains": [
    {
      "name": "ims_drift",
      "instrument": "IMS",
      "geometry": {
        "origin_m": [0.0, 0.0, 0.0],
        "length_m": 0.06,
        "radius_m": 0.01
      },
      "env": {
        "temperature_K": 300.0,
        "pressure_Pa": 500.0,
        "gas_species": "He",
        "gas_velocity_m_s": [0.0, 0.0, 0.0]
      },
      "fields": {
        "DC": {
          "EN_Td": 10.0
        }
      },
      "boundary": {
        "type": "Absorption"
      }
    },
    {
      "name": "rf_quadrupole",
      "instrument": "Quadrupole",
      "geometry": {
        "origin_m": [0.0, 0.0, 0.06],
        "length_m": 0.05,
        "radius_m": 0.005
      },
      "env": {
        "temperature_K": 300.0,
        "pressure_Pa": 0.001,
        "gas_species": "N2"
      },
      "fields": {
        "RF": {
          "voltage_V": 100.0,
          "frequency_Hz": 2000000.0,
          "phase_rad": 0.0
        },
        "DC": {
          "quad_V": 0.0,
          "axial_V": 500.0
        }
      },
      "boundary": {
        "type": "Absorption"
      }
    }
  ]
}
```

The excerpt illustrates a configuration, not a validated instrument design.
Check apertures and field coverage, use a timestep that resolves both the
interface and the RF oscillation, and compare the results after refinement.
The global collision model remains the same in both domains.

## Timing and boundaries

RK4 normally uses the configured fixed timestep; RK45 keeps per-ion adaptive
steps. The final step is shortened to the remaining simulation time. Individual
ion times and the global output sample time are not interchangeable. General
endpoint domain losses record accepted-endpoint time, not an exact crossing
time. Birth schedules are activated when the simulation reaches their scheduled
time; supported space-charge paths synchronize births to integration endpoints.
See [Output files](output-files.md).

The localized TWIMS/native-conductor CPU RK4 path, explicit numerical FieldArray
`absorb` policy, and recognized square-wave switching schedule are restricted
to single-domain configurations. They do not provide localized multi-domain
handoff. Experimental `fem_reaction` space charge also requires one domain and
its compatible P1 electrode/mesh provenance. Other space-charge models retain
their separate boundary definitions and supported combinations.

Trajectory `Absorption` is the configuration default. Reflection names remain
recognized by the parser but are rejected by production validation and the
simulation engine. Reflected-wall transport is not supported.
Electrical solve boundaries and numerical map support are separate from
transport between domains. See [Boundary conditions](boundary-conditions.md)
and [Discontinuous field integration](waveform-time-integration.md).
