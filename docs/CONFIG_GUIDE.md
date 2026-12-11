# Configuration reference

This reference describes the JSON input used by the trajectory executable. The
[configuration tutorial](../rtd/configuration.md) supplies a complete small example.
Use the specialized field, collision and reaction documents for equations and
scientific limitations. Defaults below describe the C++ loading path, not values
that a JSON Schema validator inserts into a file.

## Input documents and required structure

| Input | Structure and purpose | Selection |
| --- | --- | --- |
| Trajectory configuration | JSON object describing simulation, physics, output, ions and domains | Positional file argument to the trajectory executable |
| Species database | `species` object keyed by exact species ID | Top-level `species_database` |
| Reaction database | `reactions` array | Top-level `reaction_database`; chemistry requires `physics.enable_reactions` |
| Ion cloud | JSON object containing an `ions` array of individual particle states | `ions.from_file` |
| Molecular geometry | ICARION `molecule` JSON with named atoms | Species `geometry_file` |
| Molecular-neutral manifest | Strict GR-HSS geometry manifest | `physics.gr_hss.neutral_geometries_file` |
| vdW parameter set | Built-in ID, JSON file or inline radius document | `physics.gr_hss.vdw_parameter_set` |
| GR-HSS precompute | Compatible version-2 JSON table | Species `gr_hss_precompute_file` |
| IPM precompute | Numeric format-1 HDF5 collision table | Species `ipm_samples_file` |
| Cartesian field | FieldArray v1 HDF5 | `domains[].fields.field_array_terms[].file` |
| Native field | Supported native tetrahedral or ring/RZ artifact | Field term with matching `field_evaluation_method` |
| FieldSolver problem | Public standalone FieldSolver JSON | FieldSolver executable, optional preprocessing or FEM-SC reference |
| Geometry build specification | Geometry-builder JSON with objects and physical groups | Builder tool or preprocessing `geometry_builds[].spec` |
| Annotation | Inline UTF-8 note or note file | Top-level `metadata` or CLI note option |

A trajectory file requires `simulation`, `physics`, `output` and a nonempty
`domains` array. The executable also needs `ions`, either generated species or a
cloud file. A domain requires `name`, `instrument`, `geometry` and `env` (legacy
alias `environment`). Missing fields may fail in loading, validation or setup;
the schema and runtime do not enforce exactly the same constraints.

Other top-level keys are `path_base`, `title`, `metadata`, `species_database`,
`reaction_database`, `waveforms` and `fieldsolver_preprocessing`. There is no
supported top-level `ion_cloud` or trajectory-HDF5 restart input. Unknown keys are
not rejected uniformly by C++ loaders; validate structure separately to catch typos.
All examples below are excerpts unless identified as complete files.

## File paths and portable projects

Prefer explicit databases and `path_base: "config"` for portable projects.
Absolute paths remain absolute. Different file classes have different bases:

| Path | Resolution |
| --- | --- |
| `species_database`, `reaction_database` | Relative to the main configuration; existing files are canonicalized during path resolution |
| `ions.from_file` | Relative to the main configuration |
| Species geometry, GR-HSS and IPM/legacy sample files | Relative to the species database containing the entry |
| `physics.gr_hss.neutral_geometries_file`, custom vdW file | Relative to the main configuration |
| `physics.space_charge_fieldsolver_config` | Relative to the main configuration |
| `metadata.note_file` | Relative to the main configuration; a CLI note file instead uses the working directory |
| `output.folder`, field-term `file` | Relative to the working directory by default; relative to the main configuration with `path_base: "config"` |
| `output.trajectory_file` | Combined with the resolved output folder |
| IPM diagnostic log prefixes | Used as configured; no project-path rebasing by `path_base` |
| Preprocessing job input/output paths | Relative to the main configuration; a bare executable name remains a command lookup |
| Paths inside a standalone FieldSolver file | Follow that file's own loader rules; see [FieldSolver](../rtd/fieldsolver.md) |

`path_base` accepts exactly `config` or `working_directory`. Its omission retains
working-directory semantics for output and field-term files; it does not switch
every input to one common base. Specify a main configuration with an absolute path
when moving a project between working directories.

If no species database is specified, fallback searches `cwd/data/`, then
`cwd.parent/data/`, then up to five directories starting at the configuration base,
for `species_database_v1.json`. Reactions are loaded from an explicit database even
when disabled; otherwise their fallback search is performed only when reactions
are enabled and species are available. Fallback can select different data after a
working-directory change. Explicit paths make the intended model reproducible.

## Time and execution

| `simulation` key | Runtime default or requirement | Meaning |
| --- | --- | --- |
| `total_time_s` | Required, positive | Requested final time, s |
| `dt_s` | Required, positive | Base integration step, s; must not exceed total time |
| `write_interval` | 100, positive integer | Steps between saved states; does not refine integration |
| `integrator` | `RK4` | Production factory accepts exactly `RK4`, `RK45`, `Boris` |
| `rng_seed` | 42 | Seed for reproducible initialization and per-ion stochastic streams |
| `enable_openmp` | false | Request CPU parallelism; adaptive integration has additional threading restrictions |
| `enable_gpu` | false | Request available GPU paths; model restrictions and CPU fallback depend on the path |
| `rk45_min_step_s` | 0 | Absolute adaptive-step floor, s; zero leaves the relative floor |
| `rk45_settings.dt_min` | 0 when omitted | Alias for the floor; direct `rk45_min_step_s` takes precedence |
| `continue_from` | Empty string | Parsed legacy field; no production restart importer is dispatched |
| `continue_time_s` | 0 | Parsed legacy field; not a supported additional-time restart control |
| `auto_continue_if_active` | false | Parsed legacy field; no automatic continuation is dispatched |

`write_interval` must be positive. The authoritative simulation validation runs
before derived output-time calculations, including initial loading and CLI
finalization. Times and the base step must be finite and positive; the truncated
`total_time_s/dt_s` count must fit the supported integer step representation.
Invalid values fail with a configuration error before constructing the schedule.
Advancing a valid schedule does not overflow its integer index.

The schema's remaining `rk45_settings` properties (`abs_tol`, `rel_tol`, `safety`,
`min_factor`, `max_factor`, `max_rejects`) are reserved. They are not loaded into
production RK45 controls. Actual built-in tolerances are absolute `1e-8` for the
position/velocity components and relative `1e-6`; these are not the reserved
schema annotations. Global integrator names are case-sensitive. Although domain
integrator aliases are parsed, the production engine constructs one integrator
from `simulation.integrator`; do not use per-domain settings to request a mixed
integration calculation.

### Numerical safety settings

The optional `simulation.numerical_safety` object loads these controls. They are
additional diagnostics and responses, not a proof of numerical accuracy.

| Key | Runtime default | Meaning |
| --- | --- | --- |
| `enable_logging` | false | Enable the configured safety log |
| `verbose_mode` | false | Verbose safety reporting |
| `enable_nan_checks` | true | Nonfinite-state checks |
| `enable_bounds_checks` | false | Magnitude checks |
| `max_position_m` | 10 | Position magnitude bound, m |
| `max_velocity_ms` | `1e6` | Velocity magnitude bound, m/s |
| `max_acceleration_ms2` | `1e12` | Acceleration magnitude bound, m/s² |
| `throw_on_violation` | false | Requested exception response rather than deactivation in the safety path |
| `attempt_recovery` | false | Requested recovery behavior |

These are loaded values, not a fully dispatched safety-policy interface. The
production engine uses the logging/verbosity settings, but the nested
`safety_checks` values are not passed into the separate numerical-safety helper.
Do not rely on these parsed flags or bounds to configure enforcement or recovery.
They do not enable unsupported field or boundary handling.

## Physics controls

`physics.collision_model` is required. It selects one global model, independent of
domain-specific pressure and gas composition.

| Key | Runtime default | Meaning |
| --- | --- | --- |
| `enable_reactions` | false | Enable the loaded single-ion conversion mechanism |
| `enable_space_charge` | false | Enable the selected ion-cloud field model |
| `enable_space_charge_gpu` | false | GPU SC request; active requests are rejected |
| `space_charge_model` | `auto` | `auto`, `direct`, `grid`, experimental `fem_reaction`; `gpu` is recognized but rejected |
| `space_charge_grid_nodes` | 64 | Grid node target; minimum 8, adapted to box aspect ratio |
| `space_charge_relative_tolerance` | `1e-8` | Reduced Poisson-system relative residual, in (0,1) |
| `space_charge_max_iterations` | 5000 | Solver iteration limit, at least 1 |
| `space_charge_fieldsolver_config` | Unset | Required reference problem for enabled FEM electrode response |
| `collision_subcycles_per_step` | 1 | Equal collision update intervals inside each accepted trajectory interval |
| `collision_multi_event_mode` | false | Use at least the minimum number of collision intervals below |
| `collision_max_events_per_step` | 16 | Legacy name for the minimum collision subcycle count in multi-event mode, not a physical event cap |
| `enable_ou_thermalization` | false | OU damping/noise, supported only with Friction |
| `force_ou_for_stochastic` | false | Does not authorize an OU overlay on stochastic scattering; such combinations reject |
| `ipm_orientation_mode` | `random` | `random` or `fixed`, parsed case-insensitively |
| `ipm_fixed_orientation_index` | 0 | Nonnegative stored-table orientation index; runtime wraps by orientation count |
| `ipm_vrel_log_prefix`, `ipm_momentum_log_prefix` | Empty strings | Optional IPM CSV diagnostics |
| `gr_hss` | Built-in Mantina radius selection | Strict geometry settings described below |

Supported collision selectors, parsed case-insensitively:

| Canonical model | Accepted aliases | Inputs |
| --- | --- | --- |
| `NoCollisions` | `none`, `vacuum` | No gas momentum exchange |
| `Friction` | Case variants | Positive reduced mobility for relaxation |
| `HSS` | `hsmc` | Resolved event area and collision-active neutral data |
| `GR-HSS` | `gr_hss`, `grhss`, legacy `EHSS` | Rigid-site ion/neutral geometry and complete radius set |
| `InteractionPotentialModel` | `interaction_potential_model`, `interaction-potential-model`, `ipm` | Compatible IPM HDF5 samples |

`HSD`, `HardSphere`, `hard-sphere`, `hs` and `Langevin` are recognized but unsupported
and rejected. OU with NoCollisions or any stochastic model is rejected.
`ipm_energy_accommodation` is explicitly removed. Removed collision timing controls
are not replacements for the documented subcycling controls; their `--set` forms
reject, and unknown JSON keys may otherwise be ignored.

### Strict GR-HSS inputs

`physics.gr_hss` accepts only `vdw_parameter_set` and `neutral_geometries_file`.
The radius selection object requires exactly one of `builtin`, `file`, `inline`.
The default built-in ID is `mantina-2009`. Custom sets use
`format: "icarion-vdw-parameter-set"`, `version: 1`, `name`, optional `citation` and a
`radii_A` map of positive finite radii. Every participating element must be covered.
Missing elements do not fall back to another radius set.

The ion's `geometry_file` must resolve even for offline GR-HSS. Molecular neutrals
need the separate manifest; monatomic geometry availability and accepted environment
gas names are distinct limits. A `gr_hss_precompute_file` requires exactly one
collision-active neutral across the run and matching geometry/radius/contact
identities. See [Species inputs](../rtd/species-database.md) and
[Collision models](COLLISION_MODELS.md). The v1.1.5 online roll correction does not
change compatible version-2 offline tables. IPM's v1.1.4 sampling choices are
precomputation controls, not additional arbitrary trajectory JSON keys.

## Output

| `output` key | Runtime default | Meaning |
| --- | --- | --- |
| `folder` | `./results` | Output directory; path-base rules apply |
| `trajectory_file` | `trajectories.h5` | HDF5 file name |
| `trajectory_mode` | `full` | `full` snapshots or `minimal` final transport states |
| `print_progress` | true | Progress reporting |
| `embed_field_arrays` | false | Request external field bytes in addition to identities, subject to the embedding cap |
| `space_charge_energy` | false | Optional energy subtotal; enabled FEM reaction model and full trajectories required |
| `buffer_byte_cap` | 0 | Optional trajectory buffer limit in bytes; zero means no configured cap |
| `deep_analysis.mode` | `off` | `off`, `summary`, `sampled_events`, `full_events` |
| `deep_analysis.domain_filter_index` | -1 | -1 selects all; otherwise a valid zero-based domain index |
| `deep_analysis.sample_every_n` | 10 | Positive event sampling interval |
| `deep_analysis.max_events_per_ion` | 0 | Nonnegative event-record cap; zero means unlimited |

Legacy flat `deep_analysis_mode`, `deep_analysis_domain_filter_index`,
`deep_analysis_sample_every_n` and `deep_analysis_max_events_per_ion` are accepted.
If both forms are supplied, a flat value overrides the corresponding nested value.
Deep collision diagnostics are not a complete reaction-event log. See
[Output files](../rtd/output-files.md) and [space-charge energy](../rtd/space-charge.md#optional-fem-energy-diagnostics).
Embedding does not change trajectories and is not an automatic HDF5 replay importer.

## Domains and geometry

| Domain key | Requirement or default |
| --- | --- |
| `name` | Required string; names must be distinct across domains |
| `instrument` | Required selector; case-insensitive mapping below |
| `geometry` | Required object |
| `env` | Required environment; `environment` is a legacy alias; `env` wins if both occur |
| `fields` | Optional; omitted fields have zero amplitudes |
| `boundary` | Optional; absorption by default |
| `integrator` | Parsed selector; does not dispatch a different production domain integrator |

Instrument mapping includes IMS (`sifdt-ms`, `sifdt_ms`, `sifdt`), TIMS
(`tims_tunnel`), TWIMS (`traveling_wave_ims`, `travelling_wave_ims`), TOF, LQIT,
Quadrupole (`quadrupolerf`, `quad`), Orbitrap, FT-ICR (`ft_icr`, `fticr`, `icr`)
and Custom (`nofixedinstrument`). Runtime aliases may exceed the schema's explicit
case-sensitive enumeration. Use the canonical spelling in new files.

Geometry keys are `origin_m` (three global coordinates), `length_m`, `radius_m`,
Orbitrap `radius_in_m`, `radius_out_m`, `radius_char_m`, TOF `acc_length_m` and
`end_aperture_m`. All lengths are metres. Typed dimension defaults are zero;
`origin_m` is [0,0,0]. In particular the runtime default of `end_aperture_m` is zero,
not the schema annotation 0.001. Provide physically appropriate positive dimensions
for the selected instrument. Orbitrap requires consistent inner/outer geometry;
see its [field description](../rtd/fields-waveforms.md). A geometry block does not
supply arbitrary CAD conductor contact or expose a general rotation matrix.

## Gas conditions and flow

| `env` key | Runtime default | Meaning |
| --- | --- | --- |
| `pressure_Pa` | 101325 | Total pressure, Pa; scalar, waveform or global waveform reference |
| `temperature_K` | 300 | Bath temperature, K; numeric, not a temperature waveform |
| `gas_species` | `He` | Built-in gas name; mixture components determine the bath when provided |
| `gas_velocity_m_s` | [0,0,0] | Constant global gas velocity |
| `flow_model` | `constant` | Constant vector, uniform axial or parabolic axial flow |
| `axial_flow_velocity_m_s` | 0 | Uniform local axial speed, m/s |
| `axial_flow_max_velocity_m_s` | 0 | Parabolic centerline speed, m/s |
| `flow_parameters` | Omitted | Nested aliases for the two axial speed keys; nested values override flat values |
| `gas_mixture` | Empty | Components with individual concentrations and participation flags |

Flow aliases are `legacy` for constant; `uniform`/`axial_const` for
`axial_uniform`; and `parabolic`/`poiseuille` for `axial_parabolic`. The parabolic
axial speed is `u_max*max(0,1-r²/R²)`. For axial models, runtime flow evaluation
uses local position and geometry. If no explicit gas vector is supplied, loading
also derives a representative vector (uniform speed or half the parabolic maximum).

Pure-gas names are He, N2, Ar, O2, CO2, Ne, Air and Default. The mixture table
supports He, N2, Ar, O2, CO2, Ne and H2O. These names are case-sensitive.
A molecular geometry or species entry does not add a new public gas definition.

Each mixture component supplies `species`, `mole_fraction` and optional
`cross_section_m2`, `polarizability_m3`, `participates_in_collisions` and
`participates_in_reactions`. Both participation flags default to true.
The two optional SI property overrides default to -1 (not supplied). HSS may still
prefer a species gas-specific area or derive one from a reference gas. Ordinary
collision mixtures normalize their positive total fraction; reservoir mixtures
require a sum of one to a roundoff-only bound.

### Pure reaction reservoirs and pressure accounting

A component with collisions false and reactions true is a prescribed reaction
reservoir. Non-built-in names must explicitly set both flags. The species must be
a known neutral, reactions must be enabled and the mechanism must use the reservoir
with a positive concentration exponent. That term uses the -1 sentinel/omitted
concentration; supplying an explicit concentration as well is rejected.

Total pressure includes every component. For a reservoir mixture,
`p_i = x_i*P_total` and `n_i = p_i/(kB*T)`, after roundoff normalization of fractions.
The allowed sum error is `64*epsilon_double*number_of_components`. At 200 Pa with
He fraction 0.999 and Pentanal fraction 0.001, partial pressures are 199.8 and
0.2 Pa. Pressure waveforms update these concentrations through the same derivation.
Collision-bath density and average properties include only collision-active
components; Friction/OU does not add the reservoir density to its collision bath.
Chemical `M`/`neutral` placeholders retain total number density. Reservoirs are not
depleted by reaction events. See [Reactions](../rtd/reactions.md#collision-inactive-reaction-reservoirs).

## Fields and waveforms

Field keys are case-sensitive: `DC`, `RF`, `AC`, `TIMS` (alias `tims`),
`dipolar_excitation`, `B` (alias `magnetic`), `waveforms` and `field_array_terms`.
The upper-case TIMS or B block wins if both aliases occur. There is no supported
lower-case `dc` block or general JSON `field_array_file` shortcut in this loader;
use explicit terms.

| Block | Loaded keys and defaults |
| --- | --- |
| `DC` | `axial_V`, `quad_V`, `radial_V` default 0 V; `EN_Td` default 0 Td |
| `RF` | `voltage_V` 0 V, `frequency_Hz` 0 Hz, `phase_rad` 0; optional positive `reference_radius_m` for IMS/TWIMS |
| `AC` | `voltage_V` 0 V, `frequency_Hz` 0 Hz, `phase_rad` 0; legacy x-axis drive |
| Dipolar x/y axis | `enabled` true when an axis block is present, `amplitude_V` 0, `frequency_Hz` 0, `phase_rad` 0, `ramp` 1 |
| AC locking | `lqit_lock_enable` false, `lqit_lock_phase_rad` 0, `lqit_lock_bandwidth_Hz` 0; parsed compatibility fields; no production phase-lock feedback is dispatched |
| `B` | `enabled` false, `field_strength_T` [0,0,0], `field_gradient_T_m` [0,0,0]; `enabled_magnetic_field` is a legacy enabled alias |

Supplying `field_strength_T` auto-enables the magnetic block, even if `enabled`
was false. A gradient alone does not auto-enable it. The dipolar axis amplitude
alias `voltage_V` is accepted but cannot coexist with `amplitude_V` on the same axis.
Dipolar x/y definitions may be in `fields.dipolar_excitation`, under
`fields.AC.dipolar_excitation`, or directly under `AC.x/y`; simultaneous sources
are rejected. Dipolar definitions take precedence over the legacy single-axis
AC drive. Follow [Fields and waveforms](../rtd/fields-waveforms.md) for the actual
instrument equations and locking restrictions.

Voltage and selected frequency values accept a number, a waveform object or an
`@name` reference. The global library is top-level `waveforms`; domain-local
`fields.waveforms` takes precedence for field references. Pressure references
use the global library, not the domain field library. References resolve to private
waveform copies. Types are `constant`, `linear`, `quadratic`, `exponential`,
`sinusoidal`, `pwm`, `pulsed` and `arbitrary`. Use the
[waveform definitions](../rtd/fields-waveforms.md#waveform-definitions) for their
required parameters and interpolation/extrapolation behavior. This support does
not extend to every numeric field, phase, geometry or temperature key.

For fixed gas density, `DC.EN_Td` converts to voltage using
`axial_V(t) = EN_Td(t)*1e-21*P/(kB*T)*length_m`. Explicit `axial_V` wins. A waveform
reduced field with varying pressure requires explicit axial voltage. A scalar
EN input is converted using the initial pressure; it is not a continuous
constant-E/N feedback law. Analytical RF evaluates the configured phase as part of
its field. Waveform-valued frequency uses the implemented instantaneous phase
formula, not a general integrated-frequency chirp; see the field reference.

### TIMS axial program

`fields.TIMS` is enabled by default when its block is present. It loads
`axial_field_initial_uniform_V_m`, `axial_field_final_uniform_V_m`, `ramp_start_s`,
`ramp_end_s`, `ramp_mode`, `ramp_tau_s` and optional waveform `ramp_fraction`.
Optional arrays `z_positions_m`, `axial_field_initial_profile_V_m` and
`axial_field_final_profile_V_m` supply matched spatial profiles. Field units are
V/m, positions m and ramp times s. The axial program is
`E_z(z,t) = (1-f(t))*E_initial(z)+f(t)*E_final(z)`. Explicit `ramp_fraction` supplies
f; otherwise the configured built-in ramp applies. Defaults are zero initial/final
uniform fields, zero start/end times, `linear` mode and `ramp_tau_s = 1e-3`. See
[TIMS fields](../rtd/fields-waveforms.md) for defaults, ramp equations and validation.

### External fields and native evaluation

Every `field_array_terms` entry requires `file`. Its selectors are case-sensitive.

| Key | Runtime default | Meaning |
| --- | --- | --- |
| `scale_type` | `Constant` | `Constant`, `DC_Axial`, `DC_Quad`, `DC_Radial`, `RF`, `TWIMS` |
| `constant_V` | 1 | Constant map multiplier |
| `phase_rad`, `frequency_Hz` | 0 | RF scale controls |
| `outside_grid_policy` | `error` | `error`, `zero`, restricted `absorb` |
| `field_evaluation_method` | `stored_field` | `stored_field`, `trilinear_phi_gradient`, `ring_rz`, `native_fem` |
| `potential_interpolation` | Omitted | If present, only `trilinear`; forbidden for native methods |
| `field_derived_from_potential` | Omitted | Optional consistency assertion against the evaluation method, not an independent mode switch |
| `twims_amplitude_V`, `twims_offset_V`, `twims_frequency_Hz` | 0 | Traveling-wave amplitude, offset and frequency |
| `twims_wavelength_m`, `twims_electrode_position_m`, `twims_phase_rad` | 0 | Positive wavelength required for TWIMS; spatial center and phase |
| `twims_waveform` | `sinusoidal` | `sinusoidal` or `asymmetric_square` |
| `twims_duty_cycle` | 0.25 | Square-wave high fraction, in [0,1] |

Use [FieldArray format](FIELD_ARRAY_FORMAT.md) for sampled-grid files and
[native FEM format](NATIVE_FEM_ARTIFACT.md) for native artifacts. Requesting a native
evaluation method does not convert an unrelated Cartesian file. Native tetrahedral
and ring/RZ setup have one-domain, geometry and integrator restrictions. Native
providers require the error policy; native FEM forbids TWIMS spatial scaling.
`ring_rz` requires an unshifted, unrotated coaxial domain and forbids spatial-shift
and interpolation overrides. These checks occur during actual setup as well as
configuration loading.

The `absorb` policy is limited to one non-TWIMS CPU RK4 domain with absorbing
boundaries, without reactions, space charge or native providers. An eligible
OutsideGrid or InvalidMask sample during an RK4 stage or at the calculated final
position terminates the ion at its previous accepted position and velocity and at
the step-start time. An unsupported initial position is an error. Invalid field
data, coordinates and unrelated numerical failures remain errors. No exact crossing
localization or physical conductor-contact accuracy is implied; termination is
timestep dependent. See [Boundary conditions](../rtd/boundary-conditions.md).

`zero` explicitly returns zero for eligible numerical support failures. It does
not repair corrupt field data. Distinct terms can retain distinct policies; a
failure in an error-policy term does not become absorption by the mere presence
of an absorb term.

Recognized asymmetric-square TWIMS transitions have a restricted CPU RK4 schedule:
one domain, zero birth times, no reactions/space charge/GPU. Generic PWM, pulsed
and step-interpolated arbitrary waveforms do not gain that schedule automatically.
See [Waveform time integration](../rtd/waveform-time-integration.md).

## Boundaries and transfer

Only `Absorption` (alias `absorption`) and the supported domain-transfer rules are
available in trajectory simulations. `SpecularReflection`/`specular`,
`DiffuseReflection`/`diffuse` and `ThermalReflection`/`thermal` are recognized but
rejected. Legacy reflection parameters remain parsed but do not enable reflection.
The boundary object may carry `accommodation_coeff` (default 1) and `temperature_K`;
when a block omits temperature, the loader uses gas temperature, while an omitted
block retains the typed 300 K default. These do not affect absorption.
The [boundary reference](../rtd/boundary-conditions.md) distinguishes ordinary
endpoint domain loss, native contact and numerical field-domain absorption.

## Ion initialization and cloud files

Choose `ions.species` to generate an ensemble or `ions.from_file` to read JSON.
The loader gives `from_file` precedence if both are present; new files should
provide only one. Species entries require `id` (alias `species_id`, which wins
if both occur), positive `count`, `position` and `velocity` objects.

| Position `type` | Parameters, in metres |
| --- | --- |
| `point` | `center` |
| `gaussian` | `center`, three independent component widths `std` |
| `uniform_sphere` | `center`, `radius` |
| `uniform_cylinder` | `center`, `radius`, `length`; z-axis cylinder |
| `uniform_box` | `min`, `max` |

| Velocity `type` | Parameters |
| --- | --- |
| `fixed` | `value` vector, m/s |
| `thermal` | `temperature_K`; isotropic thermal velocity with no imposed drift |
| `kinetic` | `energy_eV`, `direction`, optional `spread_angle_deg` (default 0) |
| `gaussian` | `mean`, `std` component vectors, m/s |

Birth time defaults to zero. `birth_time_s` gives a fixed time in seconds;
`birth_time` takes precedence and may be numeric or an object. A `fixed` object
uses `time_s` (alias `value_s`); `uniform` uses `t_min_s`, `t_max_s`;
`gaussian`/`gaussian_truncated` uses the same bounds plus optional `mean_s`, `std_s`.
Gaussian defaults are the window midpoint and one-sixth of its width. The bounds
must be ordered and standard deviation nonnegative. Sampling is bounded and may
fall back to a clamped mean after rejection attempts; it is not a continuous source
term. See [Multi-domain timing](../rtd/multi-domain.md) for birth/lifecycle behavior.

An individual ion cloud has this complete structure:

```json
{
  "ions": [{
    "species": "H3O+",
    "pos": [0, 0, 0.001],
    "vel": [0, 0, 100],
    "birth_time": 0
  }]
}
```

Cloud positions use m, velocities m/s and birth times s. Mass, charge, generic CCS
and mobility are taken from the species database. Unknown or absent cloud species
are skipped with warnings; omitted position/velocity values retain their initialized
values. Prefer complete records. This reader does not consume trajectory HDF5 or
resume stochastic state. Generated/cloud input validation and model setup occur
after the CLI dry-run boundary.

## Species and reactions

The [species reference](../rtd/species-database.md) owns the full property table,
units, geometry/table formats and model requirements. The physical collision model
is selected by `physics`, not by a species `CCS_model` label. Species reference
metadata do not create temperature-dependent mobility/CCS tables. Archive the
actual input files; different cross-section quantities are not interchangeable.

The reaction database requires a `reactions` array; each entry has `id`, `reactant`,
`product` and `rate_constant`. Optional `rate_model` defaults to `Constant` and also
accepts `Arrhenius` or `ModifiedArrhenius`. Defaults are zero activation energy,
zero temperature exponent and 300 K reference temperature. `order` terms use
`species`, exponent 0/1/2 and `concentration_m3` (-1 by default, or a nonnegative
explicit number). Other negative concentrations reject. Named bath partners must
exist; placeholders `M` and `neutral` follow their documented rules.

If the sum of concentration exponents is a, the coefficient has units m^(3a)/s;
with no concentration factors it is a first-order rate in s⁻¹. Explicit zero means
zero concentration. Missing named concentrations do not become concentrations
from molecular properties in the species database. Reaction reservoirs and bath
mixtures supply them as described above.

`equilibrium`, `delta_r_H_J_mol` and `delta_r_S_J_molK` can link a reverse channel
under the restricted population-equilibrium convention. Legacy caloric keys are
converted; new inputs should use SI. There is at most one reaction per accepted
trajectory interval. Reactions update species, mass, charge, CCS and mobility but
retain position/velocity; they do not supply reaction energetics or fragment dynamics.
See [Reactions](../rtd/reactions.md) for equations, competing channels, thermochemistry,
required database partners and the incomplete event-log limitation.

## FieldSolver and preprocessing

Standalone electrostatic problems use `fieldsolver.schema.json`, the public
FieldSolver loader/bridge and an appropriate backend. Geometry-build specifications
use `fieldsolver-geometry-build.schema.json`; these are not trajectory configs.
FieldSolver outputs can supply Cartesian FieldArrays or supported native artifacts.
The [FieldSolver guide](../rtd/fieldsolver.md), [P2 guidance](../rtd/fieldsolver-p2.md)
and [native format](NATIVE_FEM_ARTIFACT.md) describe backend, mesh, geometry,
electrodes/boundaries, numerical settings, output sampling and their restrictions.

A top-level `fieldsolver_preprocessing` object accepts arrays `geometry_builds`
and `solves`. A geometry job requires `spec` and `mesh_output`, with optional
`geometry_output`, `python_executable` and `tool`. A solve job requires `config`.
Unknown job properties, missing input files, duplicate products and overwriting
inputs are rejected. The loader checks a declared future generated geometry
without demanding its contents before construction. A full build is required.
At actual execution geometry jobs precede solves, which produce the files loaded
by field terms. CLI dry-run validates requests but does not execute these jobs.

## Environment-variable inputs

| Variable | Effect |
| --- | --- |
| `ICARION_HDF5_MAX_EMBED_BYTES` | Optional nonnegative decimal byte cap for requested external-field embedding; unset means no environment cap |
| `ICARION_ADAPTIVE_SC` | Unset enables the supported adaptive SC path; `0`, `false` or `off` disables it and active RK45+SC requests reject |
| `ICARION_PYTHON` | Geometry-builder Python fallback; an explicit preprocessing job executable takes precedence |
| `ICARION_FIELDSOLVER_GEOMETRY_BUILDER` | Geometry-builder tool fallback; an explicit job tool takes precedence |
| `PATH` | Resolution of bare external-tool names |
| `OMP_NUM_THREADS`, `OMP_PLACES` and related OpenMP runtime variables | Thread/runtime placement controls; they do not substitute for enabling CPU parallel execution in the configuration |

Debug-only variables `ICARION_DEBUG_ORBITRAP_FIELD`, `ICARION_DEBUG_RK45_FORCE`
and `ICARION_DEBUG_RK45_STATE` enable diagnostic output; they do not select a new
physical model. OS identity variables used in provenance are not physical inputs.

## Supported combinations and validation limits

| Request | Production restriction |
| --- | --- |
| Friction + OU | Supported local mobility-based relaxation; no duplicate deterministic drag |
| HSS/GR-HSS/IPM + OU, or HSD/Langevin | Rejected |
| Direct SC | Free-space regularized pair model; no electrode response or universal density/particle-count validity |
| Auto SC | Selects direct only below 1000 total particles; otherwise explicit model required |
| Grid SC | Grounded cylindrical-domain correction; rejects FieldArray coupling and Orbitrap geometry |
| FEM electrode response | Experimental full-build fixed-boundary P1, one domain, explicit matching FieldArray provenance, RK4/RK45 |
| SC with Boris/GPU or stale-field integration paths | Not supported by the synchronized CPU SC coupling |
| Native localized contact | One-domain CPU RK4 absorption, without SC/reactions; native provider/support constraints apply |
| Cartesian numerical absorb | Restricted CPU RK4 scope described above; last accepted state and step-start time |
| Reflection | All three production reflection modes reject |
| Discontinuous recognized TWIMS square waves | Restricted switching schedule described above |
| IPM multiple collision-active gases in one domain | Not supported by the runtime table handler |
| GR-HSS singular offline table with multiple active neutral species | Rejected across the run |

These are implementation restrictions, not quantitative scientific acceptance.
Historical thermalization evidence, output completion or schema validity cannot
establish convergence for arbitrary transport. In particular driven HSS/TWIMS
quantitative transport, ME energy equivalence and quantitative Direct-SC transport
retain their documented limits. See [Validation](../rtd/validation.md).

## Overrides and precedence

The normal executable first applies database selections to its private parsed
configuration, then uses the existing loaders to load species and reactions from
those effective paths. Other supported `--set` options retain their later phase;
derived quantities are recomputed, and dedicated output, seed, annotation and
`--no-reactions` options take precedence before final validation. `--validate-config`
checks the effective database selections but returns before the other normal
overrides and physical setup; `--dry-run` follows the normal override path.

Supported `--set` groups include:

- Simulation: `dt_s` (`timestep`), `total_time_s` (`total_time`), `write_interval`,
  `rng_seed` (`seed`), `integrator`, `rk45_min_step_s`, `enable_gpu`, `enable_openmp`.
- Physics: `collision_model`, reaction/SC enable flags, `space_charge_model`,
  `enable_ou_thermalization`, the three collision subcycle/multi-event controls,
  `ipm_orientation_mode`, `ipm_fixed_orientation_index` and both IPM log prefixes.
- Output: `folder`, `trajectory_file` (`file`), `trajectory_mode`, `print_progress`,
  `space_charge_energy`, `buffer_byte_cap`, `deep_analysis.mode` (`deep_analysis_mode`).
- Databases: `species_database` (`database.species`), `reaction_database`
  (`database.reactions`).

Use the section prefix, for example `--set simulation.dt_s=1e-9`. The override
surface is a whitelist; it does not include every JSON setting or arbitrary domain
indexing. Unknown override keys produce a warning and are ignored; a successful exit does
not prove that a misspelled override took effect. Boolean strings accept true/false, yes/no,
on/off and 1/0. Database path overrides are selected before either database is loaded. Species
and reactions are therefore validated together using the selected data, and those
same selected files supply output content and hashes. Relative CLI database paths
are resolved from the working directory, independently of `path_base`; JSON paths
retain the main-configuration base. Empty, missing or malformed selected inputs
are rejected rather than retaining stale data. If a canonical database key and
its alias both occur, the canonical key retains precedence. Direct C++ callers
must select databases through `ConfigLoader::load` before applying other overrides;
late database relabelling of an already loaded configuration is rejected.

The annotation object supports only `note` or `note_file`, exclusively. Notes must
be nonempty NUL-free UTF-8, at most 65,536 bytes; exact bytes/line breaks are retained.
A CLI note overrides the configuration note. Notes carry human context and do not
substitute for resolved inputs and numerical provenance.

## Validation workflow and schema differences

Use both the [schema checker](../schema/README.md) and the actual executable:

```bash
python3 schema/validator.py /absolute/path/simulation.json
./build/src/icarion_main --dry-run /absolute/path/simulation.json
```

The Python checker does not insert defaults or inspect physical input files.
Dry-run loads databases and checks the resolved typed configuration, but stops
before ion generation, field loading, collision setup and preprocessing execution.
A short actual run remains necessary. Neither step establishes scientific accuracy.
For a complete small runnable pair of input files, use the
[configuration tutorial](../rtd/configuration.md#start-from-a-complete-example).

Known schema/runtime differences include required domain names, case/alias
acceptance, reserved RK45/restart controls, geometry defaults, strict GR-HSS
parameter formats, gas availability and stronger field/SC/boundary setup checks.
Conversely some unknown JSON keys are silently ignored in loading. Treat schema
annotations and accepted strings as structural information, not runtime support.
The schema README describes how to validate species and reaction databases
separately; passing a schema filename as a positional config is not that operation.

The configuration helper's supported command surface is
`python3 scripts/create_config.py --template ims --output my.json` or
`--list-templates`. Its current no-template path displays help; it is not an
interactive editor, and the advertised historical time/pressure customization
flags are not accepted by its parser. Verify generated templates through the same
schema, dry-run and short-run workflow.
