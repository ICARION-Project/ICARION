# Fields and waveforms

Each domain has a `fields` block. Analytical instrument fields, imported electric
fields and their time-dependent amplitudes are selected here. The numerical
field used by an ion depends on its current domain. This does not imply that
all field coordinates are transformed with the domain geometry.

Input blocks use uppercase `DC`, `RF`, `AC`, `B` and `TIMS`. Trajectory HDF5 stores
the domain as `/domains/domain_0`, `/domains/domain_1`, and so on, with its name
in a dataset. DC/RF/AC metadata use lowercase subgroups under `fields`.

## DC, RF and AC settings

```json
"fields": {
  "DC": {"axial_V": 10.0},
  "RF": {"voltage_V": 620.0, "frequency_Hz": 1000000.0}
}
```

This is a configuration fragment, not a complete simulation. Voltages and
frequencies default to zero unless specified.

| Block | Parameters | Interpretation |
| --- | --- | --- |
| `DC` | `axial_V`, `quad_V`, `radial_V` | Instrument-specific axial, quadrupole and radial potentials, in volts. |
| `DC` | `EN_Td` | Numeric or waveform-valued reduced field, converted to axial voltage for a fixed gas density. |
| `RF` | `voltage_V`, `frequency_Hz`, `phase_rad` | RF amplitude in volts, frequency in Hz and phase in radians. |
| `AC` | `voltage_V`, `frequency_Hz`, `phase_rad` | Legacy x-directed LQIT dipolar excitation. |
| `AC.dipolar_excitation` | `x`, `y` axis blocks | Independent LQIT drives; each axis accepts `enabled`, `amplitude_V` (alias `voltage_V`), `frequency_Hz`, `phase_rad` and dimensionless `ramp`. |

For `EN_Td`, the conversion uses

```text
N = pressure_Pa / (k_B * temperature_K)
E(t) = EN_Td(t) * 1e-21 * N
axial_V(t) = E(t) * length_m
```

One Townsend is `1e-21 V m²`. Numeric and equivalent constant-waveform inputs
produce equivalent fields. An explicit `axial_V`, whether numeric or a waveform,
takes precedence. Named and inline reduced-field waveforms retain their time
parameters; the converted axial-voltage waveform is evaluated at integration
stage times.

Numeric EN conversion retains its load-time gas-density convention. A
waveform-valued `EN_Td` requires fixed pressure and temperature. Combining it
with a pressure waveform is rejected unless an explicit `axial_V` overrides
the reduced-field conversion. Specify the axial-voltage program directly for
that combination.

Analytical RF confinement in IMS/TWIMS, LQIT, Quadrupole and TIMS uses
`cos(2π f(t)t + RF.phase_rad)`. Phase defaults to zero. FieldArray RF terms use
their own term-level `phase_rad`, rather than the analytical block's phase.
LQIT AC drives retain their configured phase, and the independent x/y dipolar
block supersedes the legacy x-only AC drive when defined.

For supported RF or AC frequency waveforms, evaluation uses `cos(2π f(t) t + φ)`
with the relevant phase convention. It does not integrate frequency over time
to produce an accumulated phase. This distinction matters when specifying a
frequency sweep.

## Analytical instrument fields

| Instrument | Main electric-field settings | Practical interpretation |
| --- | --- | --- |
| `IMS` | `DC.axial_V`, optional RF/DC quadrupole confinement | Uniform axial field `axial_V/length_m`. |
| `TIMS` | `fields.TIMS` and optional radial RF/DC | Initial and final axial profiles connected by a ramp; see below. |
| `TWIMS` | Travelling-wave map terms, optionally analytical RF | A travelling wave requires configured map terms; the instrument name alone does not generate it. |
| `TOF` | `DC.axial_V`, `geometry.acc_length_m` | Axial field `axial_V/acc_length_m` in the acceleration section, zero after it. |
| `Quadrupole` / `QuadrupoleRF` | `DC.quad_V`, `RF.voltage_V`, `RF.frequency_Hz`, optional `DC.axial_V` | Ideal quadrupole confinement and optional uniform axial field. |
| `LQIT` | RF/DC quadrupole, axial DC, optional AC | Quadrupole confinement, harmonic axial approximation and dipolar excitation. |
| `Orbitrap` | `DC.radial_V`; `radius_in_m`, `radius_out_m`, `radius_char_m` | Analytical hyperlogarithmic field. Inner/outer radii refer to z = 0, not constant radii along curved electrodes. |
| `FTICR` | `DC.radial_V`, usually uniform B | Analytical trapping electric field with magnetic cyclotron motion. |

The analytical radial quadrupole contribution uses
`E_x = -2 x U(t)/r0²` and `E_y = 2 y U(t)/r0²`, with the model's RF/DC voltage
combination. In the present IMS/TWIMS, LQIT and Quadrupole implementations,
the quadrupole block is evaluated only when the RF amplitude is nonzero.
A standalone nonzero `quad_V` with zero RF amplitude does not activate that
block. Check the actual instrument convention before using a voltage as an
electrode-to-electrode difference.

LQIT, Orbitrap and the TIMS axial model explicitly use local coordinates and
rotate their evaluated field back. IMS/TWIMS and Quadrupole analytical radial
fields use global x/y coordinates. TOF shifts the axial coordinate by the
domain origin; FTICR's trapping-field implementation uses global x/y and a
z center at `length_m/2`. Arbitrarily translating or rotating all analytical
models is therefore not interchangeable. Use matching examples and test a
transformed configuration before interpreting it physically.

`RF.reference_radius_m` can separate IMS/TWIMS analytical radial-field scale
from the trajectory domain radius. If omitted, the domain radius sets that
scale. Enlarging the transport domain without this override changes the
analytical RF field. Other instrument selections reject this override.

## Magnetic fields

```json
"fields": {
  "B": {"enabled": true, "field_strength_T": [0.0, 0.0, 3.0]}
}
```

The default magnetic configuration is disabled with zero strength. Supplying
`field_strength_T` automatically enables it, including when `enabled: false`
is also present. To disable it reliably, omit the B block or use zero strength
and zero gradient; do not rely on `enabled: false` alongside a supplied strength.

For the ordinary magnetic force, `field_gradient_T_m` supplies the three
diagonal gradients in global coordinates:
`B_i(r) = B0_i + gradient_i * r_i`. This is a limited analytical parameterization,
not an arbitrary divergence-free magnetic field model. Magnetic map providers
are not wired into the configuration path. The current Boris fallback uses
the configured uniform B when the field model does not provide magnetic data;
it does not reproduce this gradient force path. Use a uniform B when comparing
these integrators without a separately verified magnetic model.

## Waveform definitions

Supported voltage/frequency values can be numbers, inline waveform objects or
`"@name"` references. Named waveforms live in top-level `waveforms` or
`domains[].fields.waveforms`; the local definition takes precedence. The fixed-density requirement for waveform-valued `EN_Td`
still applies.

```json
"waveforms": {
  "voltage_ramp": {
    "type": "linear",
    "start": 0.0,
    "end": 500.0,
    "end_time_s": 0.001
  }
}
```

A supported field value can then use `"axial_V": "@voltage_ramp"`. Times are
absolute simulation times in seconds. A parameter's values have its own units
(volts, Hz or dimensionless fractions); a waveform does not implicitly convert
units.

| Type | Required parameters | Evaluation and defaults |
| --- | --- | --- |
| `constant` | `value` | Returns that value. |
| `linear` | `start`, `end`, `end_time_s` | Linear ramp from `start_time_s` (default 0). Before the ramp, returns `start`; at/after the end, returns `end` if `clamp` (default true), otherwise returns `start`. |
| `quadratic` | `a`, `b`, `c` | `a + b*t + c*t²` in the inclusive time window; `a` outside it. Window defaults are 0 and 1e9 s. This uses absolute t, not t minus the start time. |
| `exponential` | `amplitude`, `rate_per_s` | `offset + amplitude*exp(rate_per_s*(t-start_time_s))`. Offset defaults to 0; window defaults to 0–1e9 s; `clamp` defaults true. Before the start it holds the start value; after the end it holds the end value or returns to the start value when unclamped. |
| `sinusoidal` | `amplitude`, `frequency_Hz` | `offset + amplitude*sin(2π f t + phase_rad)`; offset and phase default to 0. No time window. |
| `pwm` | `low`, `high`, `frequency_Hz`, `duty_cycle` | Periodic high/low waveform, duty in [0,1]. Phase defaults to 0; window 0–1e9 s; `clamp` true. Time inside the window is relative to its start. Before it, returns low; after it, holds the end-phase value if clamped, otherwise low. |
| `pulsed` | `low`, `high`, `pulse_start_s`, `pulse_width_s` | High on `[pulse_start_s, pulse_start_s+pulse_width_s)`; low otherwise. Start is nonnegative and width positive. |
| `arbitrary` | `times`, `values` | Equal-length arrays with at least two strictly increasing times. `interpolation` defaults to `linear`; `step` and `cubic` are also accepted. Values outside the table hold the corresponding endpoint. |

Linear and exponential ramps and PWM require end time after start time.
Sinusoidal/PWM frequencies must be positive. In a quadratic waveform, b has
units of value/s and c of value/s²; the exponential rate has units s⁻¹.
Cubic interpolation uses Hermite polynomials with slopes estimated from
neighboring table points and may overshoot the tabulated range. For `step`,
the implementation returns the previous interval's value at an interior knot;
it is not the right-continuous square-wave clock described below.

Smooth waveforms are sampled at the integration stage times. Only recognized
square travelling-wave terms receive the explicit switching schedule in
[Discontinuous waveform integration](waveform-time-integration.md). General
library PWM/pulsed/step functions are not automatically divided at their jumps.

## TIMS axial ramp

`instrument: "TIMS"` selects the TIMS model when no external provider replaces
it. A `fields.TIMS` block can also enable that model. It calculates

```text
E_z(z,t) = (1-f(t))*E_initial(z) + f(t)*E_final(z)
```

Use `axial_field_initial_uniform_V_m` and `axial_field_final_uniform_V_m` for
uniform profiles, or `z_positions_m` with
`axial_field_initial_profile_V_m` and `axial_field_final_profile_V_m` for
piecewise linear axial profiles. Values outside the tabulated axial range
hold the endpoint values. Coordinates are local to the TIMS domain.

The ramp uses `ramp_start_s`, `ramp_end_s` and `ramp_mode` (`linear` or
`exponential`); the exponential mode uses positive `ramp_tau_s`.
An explicit `ramp_fraction` value/waveform replaces this ramp and is clipped
to [0,1]. Axial gas flow is configured separately under the domain environment.
Start with `examples/ims/ims_tims_basic.json`.

## FieldArray terms and superposition

```json
"fields": {
  "field_array_terms": [
    {
      "file": "examples/field_arrays/dc_axial_unit.h5",
      "scale_type": "Constant",
      "constant_V": 1.0,
      "outside_grid_policy": "error"
    }
  ]
}
```

The referenced example file must first be generated if absent. Fields solved
at their final physical voltages use `Constant` with `constant_V: 1.0`.
Scale a map by an electrode voltage only when it was intentionally calculated
as a unit-voltage basis field.

| Scale type | Factor |
| --- | --- |
| `Constant` | `constant_V`, default 1 |
| `DC_Axial` | `fields.DC.axial_V(t)` |
| `DC_Quad` | `fields.DC.quad_V(t)` |
| `DC_Radial` | `fields.DC.radial_V(t)` |
| `RF` | `fields.RF.voltage_V(t)*cos(2π f(t)t + phase_rad)`; positive term `frequency_Hz` overrides the domain RF frequency, otherwise the domain value is used. Term phase defaults to 0. |
| `TWIMS` | Travelling-wave term described below |

For ordinary map terms, `E_total(r,t) = sum_i scale_i(t)*E_i(r)`, plus any
retained analytical contribution. Setup suppresses analytical axial, quadrupole,
radial or RF channels already represented by the corresponding named map scale
to avoid counting them twice. Constant/TWIMS terms do not suppress those
analytical channels. Do not assume an external map replaces every analytical
setting. Inspect the configuration and selected field model when combining them.

Map coordinates are global Cartesian metres. Assigning a map to a domain does
not translate or rotate its axes. Cartesian `stored_field` is the default;
`trilinear_phi_gradient` differentiates the interpolated potential and requires
phi. Neither fills an invalid stencil or automatically retains native P2
accuracy. See the [FieldArray specification](../docs/FIELD_ARRAY_FORMAT.md).

Configured CPU terms default to `outside_grid_policy: "error"`, also for
unversioned legacy files. `zero` continues with zero contribution from an
out-of-grid term and can produce physically inappropriate trajectories.
`absorb` is restricted to the CPU RK4 configuration in
[Boundary conditions](boundary-conditions.md#numerical-field-boundaries).
Numerical support does not establish physical contact.

### Travelling-wave map terms

TWIMS terms accept `twims_amplitude_V`, `twims_offset_V`,
`twims_frequency_Hz`, `twims_wavelength_m`, `twims_electrode_position_m`,
`twims_phase_rad`, `twims_waveform` and `twims_duty_cycle`. Defaults are zero
for the first six values, `sinusoidal` for the waveform and 0.25 for duty.
A periodic term requires positive wavelength and frequency. The phase is

```text
theta(t) = 2*pi*twims_frequency_Hz*t
           - 2*pi*twims_electrode_position_m/twims_wavelength_m
           + twims_phase_rad
```

The sinusoidal factor is `offset + amplitude*sin(theta)`. The
`asymmetric_square` factor is `offset + amplitude` during the high fraction
and `offset - amplitude` otherwise. Duty is constrained to [0,1]. A Cartesian
TWIMS map is also queried at `z - twims_electrode_position_m`, so both the
phase and spatial placement depend on that parameter. A nonpositive wavelength
returns the offset rather than generating a travelling wave.

See `tools/generate_twims_ring_array_example.py` for a generated multi-map
example. Time switching, spatial resolution, collision statistics and boundary
handling require separate convergence checks. Quantitative driven stochastic
TWIMS transport convergence has not been established.

### Native tetrahedral fields

Explicit `field_evaluation_method: "native_fem"` selects a distinct P1/P2
coefficient artifact. It requires `outside_grid_policy: "error"`; no automatic
Cartesian fallback, trilinear override or spatial TWIMS scaling is supplied.
Constant/DC/RF scaling uses the same definitions above. All native terms must
share the independent analytical geometry contract.

Availability is the intersection of physical vacuum, the reference box and
supported tetrahedra. A mesh miss is not conductor contact. The supported path
requires a full build, a single absorbing cylindrical domain, CPU RK4, no
space charge and no reactions. Contact additionally requires continuous support
along the final native segment. See the [native contract](../docs/NATIVE_FEM_ARTIFACT.md)
and [FieldSolver guide](fieldsolver.md#explicit-native-tetrahedral-evaluation).

### Ring-aligned native RZ fields

`field_evaluation_method: "ring_rz"` loads a native rotational FD artifact with
finite coaxial ring surfaces aligned to RZ grid nodes. It uses retained
`solver_phi` only in geometrically proven vacuum cells. Public masked values
remain masked, and ring gaps remain vacuum. The geometry from the artifact's
provenance supplies contact events.

This path requires identical ring radii, disjoint axial slabs and one unshifted,
unrotated IMS/TWIMS domain. It retains the single-domain CPU RK4 absorbing
conductor restrictions: no space charge or reactions. Error policy is required;
spatial TWIMS shifts are rejected. An outer radial field limit is numerical
coverage, not a metal wall. Geometry-based contact does not establish
quantitative transmission or remove spatial/timestep convergence requirements.

## Output and scientific use

Field artifacts are referenced by path, size and SHA-256 by default. Keep them
for reproduction. `output.embed_field_arrays: true` requests embedding subject
to the size limit; check the recorded status. See [Output files](output-files.md#external-input-embedding).
Metadata may record static or t=0 field values and waveform definitions; retain
the original configuration when interpreting time-dependent output.

The finite-ring workflow's prescribed population, duration, timestep, pressure,
RF and eight-map requirements remain part of its validation scope. Numerical waveform
controls do not establish driven stochastic transport convergence. Agreement
in median arrival time and active fraction does not establish energy-distribution
agreement. See [Validation](validation.md).
