# Configuration files

A simulation configuration describes the instrument, the ions and gas, the fields,
and the numerical calculation. ICARION reads JSON. Start with a repository example
that represents the intended physical problem, then change its inputs deliberately.
The [detailed configuration guide](../docs/CONFIG_GUIDE.md) lists the available
settings, precedence rules and compatibility limits.

## Start from a complete example

The repository contains complete examples for
[IMS](https://github.com/ICARION-Project/ICARION/blob/main/examples/ims/ims_basic.json),
[TIMS](https://github.com/ICARION-Project/ICARION/blob/main/examples/ims/ims_tims_basic.json),
[reactions](https://github.com/ICARION-Project/ICARION/blob/main/examples/reactions/reaction_demo.json) and
[FEM electrode response](../examples/fieldsolver/fem_reaction/README.md).
Some examples need external or generated field artifacts. Check the accompanying
instructions before running them. A successful configuration check does not solve
fields or establish numerical accuracy.

The following is a complete small trajectory configuration. Save it as
`simulation.json`, together with the separate `species.json` shown on the
[species page](species-database.md#small-species-database). Its one-volt axial drop
is applied over 0.05 m. Gas momentum exchange is disabled for this first example;
the pressure entry does not activate collisions by itself.

```json
{
  "path_base": "config",
  "species_database": "species.json",
  "simulation": {
    "total_time_s": 1e-7,
    "dt_s": 1e-8,
    "integrator": "RK4",
    "write_interval": 1
  },
  "physics": {"collision_model": "NoCollisions"},
  "output": {
    "folder": "results",
    "trajectory_file": "trajectory.h5",
    "print_progress": false
  },
  "ions": {
    "species": [{
      "id": "H3O+",
      "count": 4,
      "position": {"type": "point", "center": [0, 0, 0.001]},
      "velocity": {"type": "fixed", "value": [0, 0, 0]}
    }]
  },
  "domains": [{
    "name": "drift",
    "instrument": "IMS",
    "geometry": {"origin_m": [0, 0, 0], "length_m": 0.05, "radius_m": 0.01},
    "env": {"temperature_K": 300, "pressure_Pa": 200, "gas_species": "He"},
    "fields": {"DC": {"axial_V": 1}},
    "boundary": {"type": "Absorption"}
  }]
}
```

All coordinates and lengths here are in metres, time is in seconds, pressure in
pascal, temperature in kelvin and voltage in volts. Species files use additional
units described below. JSON keys are case-sensitive: use `fields.DC`, `RF` and
`AC`, and lower-case distribution names such as `point` and `thermal`.

## What the sections mean

| Section | Physical or numerical purpose |
| --- | --- |
| `simulation` | Duration, timestep, integrator, output interval, random seed and execution controls |
| `physics` | One global collision model; optional reactions and space charge |
| `domains` | Instrument regions with their geometries, gas conditions, applied fields and boundaries |
| `ions` | Initial species, populations, position/velocity distributions and optional birth times, or a JSON ion-cloud file |
| `output` | Location, trajectory sampling format and optional diagnostics |
| `species_database`, `reaction_database` | Paths to the physical species properties and reaction mechanism |
| `waveforms` | Named time-dependent values used by field or pressure settings |
| `fieldsolver_preprocessing` | Optional geometry generation and field solves before trajectory setup |
| `metadata` | A human-readable note, independent of the physical model |

A usable trajectory configuration needs the first five sections and at least one
domain. Each domain needs `name`, `instrument`, `geometry` and `env` (the legacy
alias is `environment`). Define one of the environment names. Fields may be omitted
for a zero-field calculation. Species IDs must match their database entries exactly.

## Time, numerical method and output sampling

`total_time_s` and `dt_s` are required positive numbers. `write_interval` is a
positive integer; its default is 100. The requested recording period is
`write_interval * dt_s`, with snapshots recorded at accepted states. Adaptive or
clipped steps need not produce a snapshot every N accepted outer-loop steps.
A smaller output interval records more states but does not refine the integration.
Zero and negative intervals are rejected before the output schedule is constructed,
including values supplied through CLI overrides.

The production integrator names are exactly `RK4`, `RK45` and `Boris`. Select the
integrator globally. RK45 adapts the step using built-in error controls; its
absolute minimum step can be set with `rk45_min_step_s` or `rk45_settings.dt_min`.
The [technical reference](../docs/CONFIG_GUIDE.md#time-and-execution) describes
reserved options and the limits of per-domain settings.

Choose the timestep by convergence of the intended observable. Resolve RF motion,
field gradients, collision relaxation and boundaries; an output plot that looks
smooth is not an accuracy test. Stochastic calculations also need adequate ion
populations and independent-seed uncertainty estimates.

`rng_seed` defaults to 42. CPU OpenMP and GPU requests both default to false.
Enable OpenMP explicitly with `simulation.enable_openmp: true` when appropriate.
Adaptive execution has additional threading restrictions. GPU paths are experimental
and model-dependent; see [Installation](installation.md#optional-gpu-build).

## Gas, collisions and reactions

The domain gas is specified by pressure, temperature and species. The number density
is `N = P/(kB*T)`. Gas flow and mixtures are optional. A mixture's pressure is its
total pressure, including reaction-only reservoir partial pressures. Its components
can participate in collisions, reactions or both. See
[reaction reservoirs](reactions.md#collision-inactive-reaction-reservoirs).

`physics.collision_model` applies to the whole calculation. Pressure and gas
composition may vary by domain. Supported choices are `NoCollisions`, `Friction`,
`HSS`, `GR-HSS` and `InteractionPotentialModel`, with model-specific input data.
Friction can be combined with OU thermal fluctuations. HSD/HardSphere/Langevin and
incompatible OU combinations are rejected. Consult [Collision models](collision-models.md)
before selecting mobility, cross sections, molecular geometry or offline tables.

Set `physics.enable_reactions: true` and supply the intended reaction database to
activate chemistry. Product species and transport properties must be defined.
[Reactions](reactions.md) describes the bath-kinetics assumptions and output limits.
`enable_space_charge` is separately opt-in. The [space-charge page](space-charge.md)
distinguishes free-space pair forces, a grounded cylinder and experimental
fixed-electrode FEM response; choosing a faster method can change the physical
boundary problem.

## Fields, geometry and boundaries

Instrument selectors include IMS, TIMS, TWIMS, TOF, LQIT, Quadrupole, Orbitrap and
FT-ICR. Geometry lengths use metres. Each domain's origin is in global coordinates;
its instrument determines the local boundary description. Arbitrary rotation input
is not provided by the JSON domain loader.

Analytical fields use `DC`, `RF`, `AC`, `TIMS` and magnetic-field blocks. Applied
voltages and selected frequencies may be constants, waveform objects or `@name`
references. For fixed gas density, a waveform `DC.EN_Td` is converted to an axial
voltage using `V(t) = EN_Td(t)*1e-21*N*length_m`. Explicit `DC.axial_V` takes
precedence. A waveform reduced field with varying pressure requires explicit axial
voltage. Analytical RF includes the configured `phase_rad`.

External fields are selected with `fields.field_array_terms`. A file may supply
sampled Cartesian fields or a supported native FEM artifact; these are different
formats and evaluation methods. The evaluation method and file must agree.
See [Fields and waveforms](fields-waveforms.md),
[FieldArray format](../docs/FIELD_ARRAY_FORMAT.md) and
[native FEM format](../docs/NATIVE_FEM_ARTIFACT.md).

Trajectory boundaries support absorption and the supported domain-transfer rules.
Specular, diffuse and thermal reflection requests are rejected. FieldArray
`outside_grid_policy` defaults to `error`; `zero` and restricted `absorb` are
explicit alternatives. Absorb removes an ion after it leaves numerical field
support, retaining its last accepted state and step-start termination time.
RK4 intermediate stages and the calculated endpoint are checked. This is not a
localized physical conductor contact. See [Boundary conditions](boundary-conditions.md)
for the distinct native-contact and field-domain conventions and exclusions.

## Paths and precedence

Use `path_base: "config"` for a project that should run from different working
directories. It anchors output folders and field-term files to the main
configuration directory. Without it these two classes retain working-directory
semantics. Database paths, ion-cloud paths, note files, GR-HSS manifests and the
space-charge reference configuration have their own configuration-relative rules.
Geometry and collision-table paths in a species file are relative to that database.
The [path table](../docs/CONFIG_GUIDE.md#file-paths-and-portable-projects) lists the
exceptions and precedence. Absolute paths remain absolute.

After loading, supported `--set key=value` options can change selected settings.
The CLI has a fixed override list, not arbitrary JSON editing. Dedicated output,
seed, note and reaction-disable options are applied afterwards. Unknown override
keys warn and are ignored. Database selection through `--set species_database=...`
or `--set reaction_database=...` takes effect before the files are loaded. The
selected properties and mechanism are used for the calculation and recorded in
its output. Relative CLI database paths use the working directory. Store the effective
configuration and input files for reproducibility; a command line can change what
the original JSON requested.

A top-level `metadata` note can use `note` or `note_file`, exclusively. Notes must
be nonempty, NUL-free UTF-8 and no more than 65,536 bytes. Relative note files are
anchored to the main configuration; CLI note files use the working directory.

## Check the configuration and run a small case

From the repository root:

```bash
python3 schema/validator.py /path/to/simulation.json
./build/src/icarion_main --dry-run /path/to/simulation.json
./build/src/icarion_main /path/to/simulation.json
```

The schema checker catches structural and type errors. The executable's dry run
loads inputs and checks the resolved configuration, including CLI overrides. It
stops before ion generation, field loading, collision setup and any preprocessing
solve. It cannot certify missing field artifacts, every model combination or
scientific accuracy. A short actual run is still needed. `--validate-config` also
checks the selected databases, but returns before other normal CLI overrides and
physical setup.

For large calculations, retain exact input files and inspect output identities,
completion status and the physical observable. Schema defaults are annotations;
the loader supplies actual defaults. See [Schema documentation](../schema/README.md)
for known schema/runtime differences. A trajectory HDF5 file is not an accepted
`ions.from_file` input or a supported restart importer.
