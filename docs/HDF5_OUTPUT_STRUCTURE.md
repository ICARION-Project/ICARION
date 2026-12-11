# HDF5 output structure

Simulation output contains sampled particle states, initial conditions, selected
runtime settings and input identities. This reference describes the trajectory
writer used by `icarion_main` and its installed alias `icarion`. The simulation
format string is `/metadata/config/format_version = "2.0.0"`; it is separate from
the software version. Optional datasets extend this layout without changing that
string. The reaction summary has its own `reaction_summary_v1` contract. Readers
should test for optional paths and contract fields.

Standalone FieldSolver artifacts and collision precomputation tables have their
own formats. Their datasets are not trajectory datasets. See
[FieldArray format](FIELD_ARRAY_FORMAT.md), [native FEM artifacts](NATIVE_FEM_ARTIFACT.md)
and [precomputation tools](../tools/README.md).
A trajectory file does not automatically provide a complete restartable simulation.

## Types, dimensions and storage

`N` is the fixed number of ion slots, `T` the number of stored snapshots, `S` the
number of species in the filtered initial metadata table, `R` the number of
initially matched reactions, `P` the species-pool size, and `E` the number of retained
collision events. Indices are zero-based. Vector components are ordered x, y, z;
trajectory arrays use C ordering: time, ion, component.

The writer uses native HDF5 double, int, unsigned int, uint32, uint64 and unsigned
byte types. On the qualified Linux build these are float64, int32, uint32, uint32,
uint64 and uint8 respectively. Boolean metadata uses `NATIVE_HBOOL` (uint8 on that
build); the completion flag instead uses an integer. Readers should inspect the
stored datatype rather than assume that all logical values have the same type.
Scalar datasets have shape `()`. Most scalar text uses fixed-length C strings with
a terminating NUL. Ion names and tabular text use variable-length strings;
annotations use variable-length UTF-8 strings. The general writer does not attach
unit attributes: units are defined below and often encoded in names. Numeric
values are mostly SI, with explicit exceptions such as eV and Td.

Production trajectory batches extend the first dimension and use gzip level 2.
Chunks have at most 100 time rows for multidimensional arrays and at most 1,000
for one-dimensional arrays, with the other dimensions fixed. Older single-state
and ensemble-batch writer interfaces use gzip level 6 and can omit the numeric
species indices and per-ion times. Metadata and compact final arrays are generally
fixed-size and uncompressed. Compression ratios depend on the data. The numeric
payload of ordinary snapshots is approximately `T*(8 + 64*N)` bytes before
compression, variable-length compatibility strings and optional diagnostics.
Read slices of large arrays rather than loading every state at once.

## Initial conditions and particle lifecycle

All paths in this table are under `/ions/`. Arrays have shape `[N]` and refer to
stable ion-slot order, including ions born later and ions that become inactive.
No separate persistent ion-ID dataset is written.

| Dataset | Type | Meaning and unit |
| --- | --- | --- |
| `initial_species_id` | variable string | Species name at file creation |
| `initial_pos_x`, `initial_pos_y`, `initial_pos_z` | double | Initial coordinates, m |
| `initial_vel_x`, `initial_vel_y`, `initial_vel_z` | double | Initial velocities, m/s |
| `birth_time_s` | double | Scheduled birth time, s |
| `death_time_s` | double | Recorded deactivation time, s; `-1` means no recorded death |
| `charge_C` | double | Charge at initialization, C; not a reaction-dependent charge history |
| `field_boundary_status` | unsigned byte | Numerical field-domain termination code |

Death times and numerical field-boundary status are updated during successful
finalization. Interrupted files can retain initialization values. A negative death
time alone does not distinguish an active ion from an ion that has not yet been
born. Full trajectories do not contain explicit `active` or `born` arrays; compact
output does. Do not infer activity from a repeated position or a domain index alone.

### Numerical field-domain termination

`field_boundary_status` has three current values:

| Code | Meaning |
| --- | --- |
| 0 | No numerical FieldArray absorption recorded; includes other termination causes |
| 1 | Absorbed because field evaluation returned `OutsideGrid` |
| 2 | Absorbed because field evaluation returned `InvalidMask` |

`OutsideGrid` means outside the stored Cartesian interpolation extent;
`InvalidMask` means unsupported interpolation support according to its validity
mask. Under supported `outside_grid_policy="absorb"` configurations, an RK4 stage
or its calculated endpoint can trigger numerical absorption. The ion retains its
last accepted position and velocity, and its death time is the step-start time.
The code does not locate the exact field-boundary crossing. Termination depends
on timestep. An invalid starting position is rejected; invalid coordinates, corrupt
field data and unrelated numerical errors do not become absorption events.

These codes describe the numerical field domain, not conductor contact. They do
not classify every loss mechanism. Native tetrahedral conductor contact follows
its separate geometry contract and has no dedicated value in this dataset. See
[boundary conditions](../rtd/boundary-conditions.md) for supported combinations and
[the native artifact reference](NATIVE_FEM_ARTIFACT.md) for contact behavior.

## Sampled trajectories

The `/trajectory` group is created even in minimal mode. Its time-series datasets
are created only when snapshots are written.

| Path under `/trajectory/` | Type and shape | Meaning and unit |
| --- | --- | --- |
| `time` | double `[T]` | Global snapshot times, s |
| `positions` | double `[T,N,3]` | Position, m |
| `velocities` | double `[T,N,3]` | Velocity, m/s |
| `domain_indices` | int `[T,N]` | Cached zero-based domain index; a negative index can mean no assigned domain |
| `species_id_indices` | uint32 `[T,N]` | Index into the simulation's internal species pool |
| `time_per_ion` | double `[T,N]` | Stored per-ion clocks, s; written by the production output manager for fixed and adaptive runs |
| `species_ids` | variable string `[T,N]` | Compatibility species names; written when the flat writer receives a pool |
| `species_pool` | variable string `[P,1]` | Complete authoritative pool for numeric species indices, when supplied |

The first saved trajectory row need not be at t=0; the separate `/ions` arrays
contain initialization values. All ion slots remain in the arrays. Inactive and unborn slots contain stored state,
not NaN padding. Global snapshot time and per-ion time can differ, especially after
absorption or in asynchronous integration. The requested output period is `write_interval * dt_s`. The output manager
samples accepted states against that time threshold and anchors the next threshold
to the time actually recorded; variable or clipped integration steps need not
produce exact multiples. Saved points do not constitute a continuous trajectory
or an exact arrival-time measurement.

The production writer normally includes `species_ids`. Its numeric indices do
**not** index `/metadata/species/names`, which is filtered and sorted separately.
Production full output writes `/trajectory/species_pool` with the same authoritative
mapping used to encode the numeric indices. Flatten that array before indexing it.
Compatibility strings in historical files remain readable without a pool. Numeric-only
historical or low-level files that lack a complete pool cannot establish species
identities; the shared reader reports that limitation explicitly. Invalid pool shapes,
datatypes, duplicate/empty names or out-of-range indices also reject. Do not reconstruct
a pool by sorting the filtered metadata table. Compact output uses its own pool below.

### Optional FEM space-charge energy

With `output.space_charge_energy=true`, supported `fem_reaction` setup and full
trajectory output, five datasets share `[T]` and `/trajectory/time`:

| Dataset | Type | Meaning |
| --- | --- | --- |
| `sc_energy_kinetic_J` | double | Kinetic energy of active, born ions, J |
| `sc_energy_pair_J` | double | Signed unsoftened Coulomb pair energy, each pair once, J |
| `sc_energy_induced_J` | double | Half the sum of charge times induced potential, J |
| `kinetic_plus_sc_energy_J` | double | Sum of these three terms, J |
| `sc_energy_active_particles` | uint64 | Included population |

Values are evaluated from accepted sampled states. The sum excludes applied fields,
collisions and reactions and is not total system energy. Population changes can
change it. `/metadata/config/space_charge_energy_enabled` and
`space_charge_energy_contract` record availability and definition. No time-resolved
space-charge field snapshots are recorded. See [space charge](../rtd/space-charge.md)
for the supported coupling and force contract.

## Compact final-state output

`output.trajectory_mode="minimal"` suppresses trajectory snapshots. At successful
finalization `/analysis/minimal_transport/` contains the following arrays:

| Dataset | Type and shape | Meaning and unit |
| --- | --- | --- |
| `final_pos_x`, `final_pos_y`, `final_pos_z` | double `[N]` | Final stored coordinates, m |
| `final_vel_x`, `final_vel_y`, `final_vel_z` | double `[N]` | Final stored velocities, m/s |
| `ion_time_s`, `birth_time_s`, `death_time_s` | double `[N]` | Particle clock and lifecycle times, s; death sentinel `-1` |
| `domain_index` | int32 `[N]` | Final cached domain index |
| `species_id_indices` | uint32 `[N]` | Index into this group's `species_pool` |
| `active`, `born` | uint8 `[N]` | Stored flags, 0 or 1 |
| `species_pool` | variable string `[P,1]` | Complete available pool, if nonempty |
| `description` | scalar string | Compact-output description |

Use both `active` and `born` when counting active particles. The initial-condition
and metadata groups remain available. Numerical field-boundary codes remain in
`/ions/field_boundary_status`, not in a second compact status array.

## Collision diagnostics

`output.deep_analysis.mode` defaults to `off`. Other modes are `summary`,
`sampled_events` and `full_events`. Enabled diagnostics write
`/analysis/deep_collision/` at the end of the run. They collect reported stochastic
collision events, not deterministic drag steps or chemical reaction events. The
optional domain filter is a zero-based domain index; `-1` means all domains.

| Dataset under `/analysis/deep_collision/` | Type and shape | Meaning and unit |
| --- | --- | --- |
| `mode` | scalar string | Selected collection mode |
| `domain_filter_index` | scalar int | Domain filter, default `-1` |
| `sample_every_n` | scalar int | Sampling interval, default 10 |
| `max_events_per_ion` | scalar int | Retained-event limit, default 0 (unlimited) |
| `collisions_total` | int32 `[N]` | All reported collisions passing the filter |
| `cooling_axial_count`, `heating_axial_count` | int32 `[N]` | Counts with negative or positive delta-pz, respectively |
| `sum_delta_px_kgms`, `sum_delta_py_kgms`, `sum_delta_pz_kgms` | double `[N]` | Summed ion momentum changes, kg m/s |
| `sum_delta_px2_kg2m2s2`, `sum_delta_py2_kg2m2s2`, `sum_delta_pz2_kg2m2s2` | double `[N]` | Sum of squared component changes, kg² m²/s² |
| `sum_delta_ke_eV` | double `[N]` | Sum of ion kinetic-energy changes, eV |
| `mean_delta_px_kgms`, `mean_delta_py_kgms`, `mean_delta_pz_kgms` | double `[N]` | Component sum divided by collision count, kg m/s |
| `mean_delta_ke_eV` | double `[N]` | Energy sum divided by collision count, eV |

Means are zero where the count is zero. The axial count labels classify the sign
of momentum change along z; they do not prove kinetic cooling or heating.

When at least one event is retained, the `events` subgroup contains parallel `[E]`
arrays. `sampled_events` retains the first and then every Nth event per ion;
`full_events` retains each event subject to `max_events_per_ion`. Summary sums use
all reported filtered events regardless of retention. Parallel append order is
not a global chronological ordering; sort by time for time-based analysis.

| Dataset under `events/` | Type | Meaning and unit |
| --- | --- | --- |
| `time_s` | double | Collision update's assigned time, s |
| `ion_index` | uint32 | Zero-based ion slot |
| `domain_index` | int32 | Zero-based collision domain |
| `delta_px_kgms`, `delta_py_kgms`, `delta_pz_kgms` | double | Ion momentum change, kg m/s |
| `delta_ke_eV` | double | Ion kinetic-energy change, eV |
| `vx_before_ms`, `vy_before_ms`, `vz_before_ms` | double | Pre-collision ion velocity, m/s |
| `vx_after_ms`, `vy_after_ms`, `vz_after_ms` | double | Post-collision ion velocity, m/s |
| `v_rel_before_ms` | double | Pre-collision ion-neutral relative speed, m/s |
| `sigma_event_m2` | double | Cross section used in the event-rate hazard, m² |
| `sigma_mt_m2` | double | Momentum-transfer cross section, m²; NaN when unavailable |
| `x_m`, `y_m`, `z_m`, `radius_m` | double | Position and sqrt(x²+y²), m |
| `vr_before_ms` | double | Radial pre-collision velocity, m/s; zero at radius ≤ 1e-15 m |
| `ejected_flag` | uint8 | Whether this reported collision ejected the ion, 0 or 1 |

The event time is assigned at the middle of the collision substep, not obtained
by continuous collision-time localization. Stored momentum kicks already represent
scattering. Do not apply a second momentum-transfer correction. Diagnostic collection
uses a CPU per-ion collision path where required and can increase runtime and file
size. These records are not a complete molecular encounter history.

## Configuration and model metadata

All entries below are scalar unless a shape is shown. Text fields are strings;
logical settings are HDF5 booleans unless explicitly identified as integer flags.

### `/metadata/config/`

| Fields | Type | Meaning and unit |
| --- | --- | --- |
| `format_version` | string | Simulation format string `2.0.0` |
| `dt_s`, `total_time_s` | double | Base timestep and requested duration, s |
| `total_steps`, `write_interval` | int | Derived base-step count and output interval in steps |
| `integrator` | string | Globally selected integration method |
| `collision_model`, `collision_model_input_token` | string | Canonical model and original selector |
| `collision_model_used_legacy_alias` | bool | Whether a legacy selector was used |
| `enable_reactions`, `enable_space_charge`, `enable_space_charge_gpu`, `enable_gpu` | bool | Effective requested switches; not proof of actual GPU execution |
| `output_file`, `trajectory_mode` | string | Trajectory filename and `full`/`minimal` |
| `embed_field_arrays`, `space_charge_energy_enabled` | bool | Output switches, both default false |
| `space_charge_model`, `space_charge_selected_model` | string | Selector and selected model (`disabled`, `direct`, `grid`, `fem_reaction`) |
| `space_charge_grid_nodes`, `space_charge_max_iterations` | int | Configured numerical parameters |
| `space_charge_relative_tolerance` | double | Configured relative convergence tolerance |
| `space_charge_boundary_contract`, `space_charge_update_contract` | string | Boundary-response and update contracts |
| `space_charge_energy_contract`, `space_charge_field_snapshots` | string | Energy definition or `not_recorded`; field snapshots are `not_recorded` |
| `config_json` | string | Original parsed configuration with applied database selections and supported CLI configuration overrides; not all runtime defaults/state |
| `config_json_status` | string | Present on the bounded file-fallback path, using embedding status vocabulary |

For enabled FEM reaction coupling, additional string datasets are
`space_charge_fieldsolver_config`, `space_charge_coupling_sha256`,
`space_charge_self_field_contract`, `space_charge_force_contract` and
`space_charge_provenance_role`. They identify the reference solve inputs and the
runtime force/self-field contract. The numerical runtime settings remain under
`/metadata/config/`; the reference FieldSolver configuration is not the SC solve.

`integrator_params/` contains string `name`, boolean `openmp_enabled`, integer
`gpu_collision_threshold` (5000) and `gpu_space_charge_threshold` (0). The OpenMP
flag here is the configuration setting, distinct from build capability. For RK45
it also contains doubles `rk45_atol`, `rk45_rtol`, `rk45_safety_factor`,
`rk45_min_step_factor`, `rk45_max_step_factor`, `rk45_min_step_s`,
`rk45_max_step_increase`, `rk45_max_step_decrease` and
`rk45_absolute_min_step_s`. Step limits are seconds; scaling factors and relative
tolerance are dimensionless. The absolute tolerance follows the strategy's state
error convention; do not treat it as a new user-supplied physical uncertainty.
Runtime settings are preferred, with strategy defaults used when unavailable.

`derived_summary/` contains integer `num_domains`, `num_species_db` and
`num_reactions_db`, counting the loaded configuration/databases, not the filtered
metadata tables.

### `/metadata/physics/`

String datasets are `collision_handler`, `collision_model_input_token`,
`reaction_handler` and `collision_mixture_limit` (the descriptive value
`8 (GPU helper)`). `collision_model_used_legacy_alias` is boolean.
`reaction_gpu_threshold` and `collision_gpu_threshold` are integers 2000 and 5000.
These are configuration/dispatch descriptions. In particular, the writer names
`StochasticReactionHandler` when reactions are enabled and does not thereby certify
which backend processed each reaction. Experimental CUDA batch reaction counters
exclude reactions executed in the CUDA batch; the wrapper exposes CPU-handler
statistics, including CPU fallback. A complete reaction-event history is not written.

### Original inputs and effective settings

The normal executable saves `<trajectory-stem>.config.json` next to the output and
embeds that text as `/metadata/config/config_json`. It starts from the original
JSON. The same typed assignment that applies each supported `--set` key records its
value in this snapshot, using the canonical path for aliases. Database selections
are captured before loading; dedicated output, seed, buffer-cap and reaction-disable
flags take precedence and are recorded where applied. The embedded snapshot and
adjacent JSON contain the same text. CLI annotations are stored separately.
The snapshot does not serialize every default, derived value, resolved path or
internal runtime setting. Read selected metadata, diagnostics and original inputs
together; do not use this snapshot alone to replay a calculation.

Database CLI overrides are selected **before** species and reactions are loaded.
The selected databases determine physical data and recorded database identities,
assuming input files remain unchanged during execution. Relative CLI database paths
use the working directory. JSON database paths use the main configuration base.
The original configuration blob and its hash still describe the original file,
which may name a different database. Preserve the command line and exact files.

## Reproducibility and input identities

Under `/metadata/reproducibility/`:

| Fields | Type | Meaning |
| --- | --- | --- |
| `global_seed` | unsigned int | Effective simulation seed |
| `rng_algorithm`, `seed_scheme`, `per_ion_rng_scope` | string | Physics RNG description: `std::mt19937_64`, `global_seed + ion_index`, scope `collisions,reactions,stochastic_forces` |
| `git_hash`, `code_version`, `build_type`, `compiler_cxx`, `build_info` | string | Recorded software/build descriptions; unavailable identities can be `unknown` |
| `git_dirty`, `openmp_enabled` | bool | Configure-time git-state marker and compiled OpenMP capability |
| `openmp_threads` | int | Recorded maximum OpenMP thread count, 1 without OpenMP |
| `build_identity_epoch`, `build_identity_epoch_origin` | string | Build epoch and how it was selected |
| `cuda_version` | string, CUDA build only | Compiled CUDA version description |
| `embed_max_bytes` | little-endian uint64, optional | Explicit per-file embedding limit, bytes |

Ion initialization uses a separate `std::mt19937` generator seeded from the same
configuration seed. The RNG description does not serialize the complete RNG state
or establish bitwise equivalence across builds, platforms or changed algorithms.
Software metadata is not a substitute for an externally verified source/build hash.

`direct_space_charge_policy/` is present as a policy description even when SC is
disabled. Strings are `contract`, `scope`, `pair_predicate`, `radial_kernel`.
Doubles are `softening_m` (m), `exclusion_softening_squared_ratio` (dimensionless),
`exclusion_min_distance_squared_m2` and
`effective_exclusion_distance_squared_m2` (m²). Its scope is the public CPU direct
model, including `auto` when direct is selected; it does not define FEM reaction physics.

### Collision geometry and table provenance

When the collision handler supplies provenance,
`/metadata/reproducibility/collision_model/` contains strings `canonical_model`,
`input_token`, `execution_path`, `backend`, `contact_rule`, `orientation_sampler`,
boolean `cuda_requested` and unsigned-int `whole_handler_cpu_fallback_count`.
This records setup provenance rather than a time history of backend use.

| Subgroup | Datasets, all scalar strings unless indicated |
| --- | --- |
| `vdw_parameter_set/` | `name`, `source_kind`, `canonical_json`, `physical_sha256`, `original_input`, `original_input_sha256` |
| `geometries/` | unsigned-int `count`; `geometry_<i>/role`, `species_id`, `source_label`, `canonical_json`, `geometry_sha256`, `original_input`, `original_input_sha256` |
| `precomputes/` | unsigned-int `count`; `precompute_<i>/ion_species`, `neutral_species`, `scientific_content_sha256`, `source_filename` |

Geometry and scientific-content hashes identify the corresponding canonical or
scientific representation. They are not interchangeable with a whole-file byte
hash. Coverage depends on the handler; absence is not proof that no external
collision input was used. IPM tables retain their separate table provenance format.

### Embedded inputs and external fields

`input_hash/` contains scalar strings `config_sha256`, `species_db_sha256` and
`reaction_db_sha256`. A hash can be `N/A` or `ERROR` when unavailable. These hashes
refer to source-file bytes, not a normalized JSON object or the partial runtime snapshot.

For each of `config_json`, `species_db_json` and `reaction_db_json`, `input_blobs/`
contains scalar string `<name>_filename` and `<name>_status`. The scalar text payload
`<name>` is present only for status `embedded`. Statuses are `embedded`,
`not_configured`, `missing`, `read_error`, and `skipped_size_limit`.
The default embedding limit is unrestricted for these JSON inputs.
`ICARION_HDF5_MAX_EMBED_BYTES` sets a nonnegative decimal per-file byte limit;
zero permits only empty inputs. Invalid syntax is rejected before output truncation.
The normal in-memory runtime snapshot is not bounded by this file-input limit.

FieldArray and native field files named by domain field terms are referenced under
`input_hash/field_arrays/`. `files` and `sha256` are variable-string arrays `[F,1]`,
absent when no paths exist. Entries follow configured domain/term order and may
include duplicates. `details/field_<i>/` contains string `filename`, `sha256` and
`payload_source` (`blob_<j>`), plus `resolved_filename` if canonicalization succeeds
and little-endian uint64 `size_bytes` if the size is available. If present as scalar
string root attributes in the artifact, these descriptions are copied as string
**datasets** in the detail entry:

`field_array_format_version`, `native_fem_format`, `native_fem_format_version`,
`coordinate_system`, `axis_order`, `storage_order`, `indexing_semantics`,
`electric_field_convention`, `validity_semantics`, `units_coordinates`,
`units_field`, `units_potential`.

`input_blobs/field_arrays/` always exists. Each configured reference has string
`blob_<i>_filename` and `blob_<i>_status`; status defaults to `disabled_by_config`.
With `output.embed_field_arrays=true`, the writer attempts a uint8 `[B]` dataset
`blob_<i>` containing the entire external HDF5 file, subject to the same size limit.
It does not copy the artifact's datasets into the trajectory tree. References to
the same filesystem object can share a hard-linked payload. Inspect statuses and
hashes before extracting or relying on embedded bytes. FieldSolver input provenance
inside an external field file is not automatically expanded into trajectory metadata.

Enabled FEM reaction coupling additionally writes `/space_charge_provenance/`.
Its string attributes are `format_version="1.0.0"`, `physical_model`,
`runtime_interpolation` and `replay_contract`. Byte datasets `[B]` include
`resolved_config`, optional `source_config`, `geometry`, `mesh` and optional
`geometry_build_spec`, according to the supplied reference inputs. Each carries
string attributes `source_path` and `sha256`. This is the exception to the general
metadata-as-datasets convention. It records the reference FieldSolver inputs,
not a complete trajectory restart state or changing SC field.

## Domains and field settings

Each `/domains/domain_<i>/` corresponds to zero-based configuration order.
Scalar strings `name`, `instrument` and `solver` describe the domain. The stored
`solver` is a domain configuration label; production integration is selected
globally and this label does not prove separate domain dispatch.

| Relative group | Fields | Type and shape | Unit/meaning |
| --- | --- | --- | --- |
| `geometry/` | `length_m`, `radius_m`, `radius_in_m`, `radius_out_m` | scalar double | m |
| `geometry/` | `origin_m` | double `[3]` | x, y, z origin, m |
| `environment/` | `pressure_Pa`, `temperature_K` | scalar double | Total pressure, Pa; temperature, K |
| `environment/` | `gas_species` | scalar string | Gas selector |
| `environment/` | `particle_density_m3`, `collision_particle_density_m3` | scalar double | Total and collision-active number densities, m⁻³ |
| `environment/` | `mean_thermal_velocity_ms` | scalar double | Cached mean thermal speed, m/s |
| `environment/` | `gas_velocity_ms` | double `[3]` | Configured gas velocity vector, m/s |
| `environment/` | `collision_properties_applicable` | scalar bool | Whether collision-active density is positive |
| `environment/` | `pressure_convention`, `mixture_property_basis` | scalar string | Total ideal-gas pressure includes reaction reservoirs; collision properties use normalized active fractions |
| `fields/dc/` | `axial_V`, `radial_V`, `quad_V` | scalar double | V |
| `fields/dc/` | `EN_Td` | scalar double | Reduced electric field, Td = 10⁻²¹ V m² |
| `fields/rf/` | `voltage_V`, `frequency_Hz`, `phase_rad` | scalar double | V, Hz, rad |
| `fields/ac/` | `voltage_V`, `frequency_Hz` | scalar double | V, Hz |

These are selected configuration/cache values, not sampled field or gas histories.
Field values are constants or evaluations at t=0; the metadata helper falls back
to zero if an unconfigured value cannot be evaluated. They do not reconstruct every
analytical, external, flow or time-dependent setting. Preserve the input documents.

`environment/gas_mixture/component_<i>/` exists for configured components.
`species` and `role` are scalar strings; roles are `reaction_reservoir`,
`collision_gas` or `inactive_defined_gas`. Booleans are
`participates_in_collisions` and `participates_in_reactions`. Scalar doubles are
`mole_fraction_input`, `mole_fraction_resolved` (dimensionless),
`partial_pressure_Pa` (Pa), `density_m3` (m⁻³), `cross_section_override_m2` (m²)
and `polarizability_override_m3` (m³). Collision-participating components additionally
store `neutral_mass_kg`, `neutral_radius_m` and `neutral_polarizability_m3` in kg,
m and m³. Both override fields default to `-1`; negative values mean use default properties
(or ion CCS for the cross section). Resolved neutral properties are separate fields.

### Stored waveforms

`fields/waveforms/<name>/` contains the domain field waveform library when nonempty.
Inline field waveforms are collected as `dc_axial_V_inline`, `dc_radial_V_inline`,
`dc_EN_Td_inline`, `dc_quad_V_inline`, `rf_voltage_V_inline`,
`rf_frequency_Hz_inline`, `ac_voltage_V_inline` and `ac_frequency_Hz_inline`.
Every waveform has scalar string `type`. Type-specific fields are:

| Type | Additional datasets |
| --- | --- |
| `constant` | double `value` |
| `linear` | doubles `start_value`, `end_value`, `start_time_s`, `end_time_s`; bool `clamp` |
| `quadratic` | doubles `a`, `b`, `c`, `start_time_s`, `end_time_s` |
| `exponential` | doubles `offset`, `amplitude`, `rate_per_s`, `start_time_s`, `end_time_s`; bool `clamp` |
| `sinusoidal` | doubles `offset`, `amplitude`, `frequency_Hz`, `phase_rad` |
| `pwm` | doubles `low_value`, `high_value`, `frequency_Hz`, `duty_cycle`, `phase_rad`, `start_time_s`, `end_time_s`; bool `clamp` |
| `pulsed` | doubles `low_value`, `high_value`, `pulse_start_s`, `pulse_width_s` |
| `arbitrary` | double arrays `[K]` `times_s`, `values`; scalar string `interpolation` (`linear`, `step`, `cubic`) |

Unless marked arrays, waveform entries are scalar. Times are seconds, frequency
is Hz, phase radians, rate s⁻¹ and duty cycle dimensionless. Values, offsets and
amplitudes have the unit of the field they drive. Quadratic coefficients `a`, `b`
and `c` have that unit, that unit/s and that unit/s² respectively. This group does
not promise a complete serialization of every global or environment waveform.

## System, species and reaction tables

`/metadata/system/` stores scalar strings `hostname`, `os`, `kernel` and UTC
`timestamp` (`YYYY-MM-DDTHH:MM:SSZ`). `username` is optional. When available,
`cpu_model` is a string, `cpu_cores` an integer count from the platform information,
and `memory_gb` a double in GiB despite its historical name. CUDA/device information
can add string `gpu_model`, `driver_version` and double `gpu_memory_gb` (GiB).
Availability depends on the operating system and build.

`/metadata/species/` is filtered at file creation to species referenced by initial
ion slots. `names` is a variable-string `[S]` array; `mass_kg`, `charge_C`,
`mobility_m2Vs` and `ccs_m2` are double `[S]` arrays in kg, C, m²/(V s) and m².
The mobility is the species reduced mobility, not a measured per-ion drift mobility.
This table is not the entire database and is not refreshed with reaction products.

`/metadata/reactions/` is present only when enabled reactions match an initially
referenced reactant. `id`, `reactant_1`, `reactant_2` and `product_1` are variable
strings `[R,1]`. `type` is int `[R]`; `rate_constant_m3s` is double `[R]`.
The versioned `metadata_contract` scalar string is `reaction_summary_v1`. Additive
fields define the base coefficient without assigning universal m³/s units:

| Dataset under `/metadata/reactions/` | Type and shape | Meaning |
| --- | --- | --- |
| `metadata_contract` | scalar string | `reaction_summary_v1` |
| `base_rate_constant` | double `[R]` | Independent k₀ or Arrhenius prefactor A; NaN for dynamically derived equilibrium reverse rates |
| `base_rate_constant_units` | string `[R,1]` | `s^-1` for neutral concentration order 0, `m^3 s^-1` for 1, `m^6 s^-1` for 2, generally `m^(3*n) s^-1`; `not_applicable` for derived reverse coefficients |
| `neutral_concentration_order` | int `[R]` | Sum of neutral order-term exponents, excluding the single ion reactant |
| `rate_model` | string `[R,1]` | `constant`, `arrhenius`, `modified_arrhenius` or `equilibrium_reverse` |
| `legacy_fields_contract` | scalar string | Meaning and sentinels of the retained legacy fields |

`rate_constant_m3s` retains the independent base k₀/A only where neutral order is 1;
otherwise it is NaN. It is not necessarily a rate evaluated at the domain temperature.
`type` retains the legacy two-body code 2 for neutral order 1; other orders use 0,
meaning not representable by that legacy code. This field is not the rate-model enum.
`reactant_2` remains an empty legacy placeholder, not a reconstruction of neutral
partners. Historical files without `metadata_contract` used less complete legacy
metadata; do not apply the corrected contract to them automatically. Readers that
assumed finite legacy rates must handle the explicit NaN sentinel or use the new fields.
The dataset paths, ranks and datatypes of legacy fields remain unchanged.

Use the selected embedded reaction database for complete temperature laws, partners,
concentration orders and thermochemistry, including the rules for generated reverse
rates. The summary and sampled species changes do not constitute a complete reaction-
event history. These metadata fields do not change reaction selection or rates.

## Annotations and completion

Optional `/metadata/annotations/` contains scalar UTF-8 strings `note`, `source`
(`inline` or `file`), `source_filename` and `note_sha256`. The note is nonempty,
NUL-free and limited to 65,536 UTF-8 bytes; its hash covers the exact note bytes.
CLI annotation takes precedence over configured annotation. It is human context,
not a physical input or a complete provenance record.

| Path under `/metadata/completion/` | Type | Meaning |
| --- | --- | --- |
| `success` | scalar int | 1 after successful output finalization, 0 for an explicitly incomplete finalization |
| `final_time_s` | scalar double | Reported final global time, s |
| `active_ions` | scalar int | Active and born count at successful completion |
| `completion_timestamp` | scalar string | UTC completion time |

Before finalization the completion group is absent. Destructor cleanup attempts
`success=0` only after at least one trajectory flush, and uses `active_ions=0` as
an unknown-count placeholder. Early failures, minimal runs that fail before
finalization, process termination and unwritable output can leave no marker at all.
There is no general structured error-message dataset. Some final output operations
report warnings rather than abort, and collision diagnostics are written after
normal output finalization. Check the process exit status, logs, completion marker
and required dataset shapes together; `success=1` alone is not an integrity proof.

## Reading and checking output

Use h5py, MATLAB `h5info`/`h5read`, Julia HDF5.jl or the HDF5 command-line tools to
inspect stored paths and types. Do not assume that optional datasets are present.
For numeric species names in either mode, flatten the corresponding `species_pool`
before indexing it. A pool is not interchangeable with the initial species table.

```python
import hashlib
import h5py
import numpy as np

with h5py.File("trajectory.h5", "r") as f:
    if "metadata/completion/success" not in f:
        raise RuntimeError("No completion marker")
    if int(f["metadata/completion/success"][()]) != 1:
        raise RuntimeError("Incomplete simulation")
    if "trajectory/positions" in f:
        time_s = f["trajectory/time"][:]
        final_positions_m = f["trajectory/positions"][-1, :, :]
        if "trajectory/species_ids" in f:
            final_species = f["trajectory/species_ids"].asstr()[-1, :]
        else:
            pool = f["trajectory/species_pool"].asstr()[:].reshape(-1)
            final_species = pool[f["trajectory/species_id_indices"][-1, :]]
        per_ion_time_s = f["trajectory/time_per_ion"][-1, :]
    else:
        g = f["analysis/minimal_transport"]
        final_positions_m = np.column_stack([g["final_pos_" + a][:] for a in "xyz"])
        pool = g["species_pool"].asstr()[:].reshape(-1)
        final_species = pool[g["species_id_indices"][:]]
    path = "metadata/reproducibility/input_blobs/species_db_json"
    if path in f:
        raw = f[path][()]
        expected = f["metadata/reproducibility/input_hash/species_db_sha256"].asstr()[()]
        assert hashlib.sha256(raw).hexdigest() == expected
```

For an arrival-time observable, define the scoring plane and crossing direction
explicitly and derive crossings from sampled positions and suitable time values.
Do not substitute `death_time_s` for arrival time: it can represent a numerical
field-domain loss or another lifecycle event. Any interpolation between samples
adds an analysis assumption whose timestep convergence must be assessed.
