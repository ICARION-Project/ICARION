# Output files

ICARION stores particle states and simulation metadata in HDF5. Use these files
to inspect trajectories, compare species and calculate the observable defined for
your experiment. The [HDF5 reference](../docs/HDF5_OUTPUT_STRUCTURE.md) gives the
complete dataset names, types, dimensions and optional groups.

## Choose what to record

Full output records positions and velocities at selected times. Minimal output
stores the final state of every ion and saves space when the trajectory is not
needed. This output fragment selects full trajectories:

```json
{
  "output": {
    "folder": "./results",
    "trajectory_file": "trajectory.h5",
    "trajectory_mode": "full",
    "print_progress": true,
    "embed_field_arrays": false
  }
}
```

The default directory is `./results`, filename `trajectories.h5` and mode `full`.
`simulation.write_interval` defaults to 100 and must be positive. Recording more
frequently increases file size; it does not refine the integration timestep.
A byte cap for the trajectory buffer can be set in JSON or with
`--set output.buffer_byte_cap=...` or `--buffer-byte-cap BYTES`; zero disables it.
The dedicated option takes precedence. It constrains the trajectory buffer, not
total simulation memory. See the [CLI reference](../docs/CLI_USAGE.md).

## Read particle states

Full output uses `/trajectory/time` in seconds and `positions` and `velocities`
with dimensions `[time, ion, component]`. Components are x, y, z; units are metres
and metres per second. `/trajectory/time_per_ion` stores particle clocks. Those
clocks can differ from global snapshot time after a particle stops or with adaptive
integration. Ion slots remain in the file after deactivation and before birth.
Repeated positions do not by themselves establish that an ion is active.

`/ions/` stores initial coordinates, velocities, species, charge and birth times,
plus final death times when finalization succeeds. A death time of `-1` means that
no death was recorded; an ion can still be unborn. Initial charge is not a history
of charge changes during reactions. Full-output species names normally appear in
`/trajectory/species_ids`. Numeric indices refer to `/trajectory/species_pool`,
not the filtered `/metadata/species/names` table. Historical string output needs
no pool. Numeric-only files without a valid complete pool cannot identify species;
the shared reader reports the limitation rather than guessing.

Minimal output leaves the `/trajectory` group without snapshots and writes
`/analysis/minimal_transport/`. It contains final coordinates, velocities, per-ion
time, birth/death times, domain index, `active` and `born` flags, and species indices
with their `species_pool`. Both flags must be true for an active, born ion.

## Check completion before analysis

A completed output normally has `/metadata/completion/success=1`. Missing completion
metadata or `success=0` means that completion was not established. The process exit
status and logs must also be checked: interrupted or unwritable files can lack a
marker, and some optional final writes can produce warnings. Check that the datasets
your analysis needs are present and have consistent lengths.

```python
import h5py

with h5py.File("trajectory.h5", "r") as f:
    if "metadata/completion/success" not in f:
        raise RuntimeError("Completion was not recorded")
    if int(f["metadata/completion/success"][()]) != 1:
        raise RuntimeError("The simulation is incomplete")
    if "trajectory/positions" in f:
        t = f["trajectory/time"][:]
        z = f["trajectory/positions"][:, :, 2]
        species = f["trajectory/species_ids"].asstr()[:]
        print(t.shape, z.shape, species[-1])
    else:
        g = f["analysis/minimal_transport"]
        selected = g["active"][:].astype(bool) & g["born"][:].astype(bool)
        print(g["final_pos_z"][:][selected])
```

For an arrival-time spectrum, define a scoring plane and crossing direction.
Sampled positions may require interpolation and a timestep check. Death times are
not generally arrival times.

## Understand losses and diagnostics

`/ions/field_boundary_status` records numerical FieldArray absorption: 0 means no
such event was recorded, 1 means `OutsideGrid`, and 2 means `InvalidMask`.
`OutsideGrid` concerns the stored Cartesian extent; `InvalidMask` concerns its
valid interpolation support. Absorbed ions retain the last accepted state and
step-start death time. The crossing is not localized exactly and depends on timestep.
This is not physical conductor-contact detection, and the codes do not describe
all other termination causes. See [boundary conditions](boundary-conditions.md).

Optional collision diagnostics provide per-ion momentum and energy summaries and,
when requested, sampled collision events under `/analysis/deep_collision/`.
Event-rate and momentum-transfer cross sections have different roles; unavailable
momentum-transfer values can be NaN. The labels for axial cooling/heating count the
sign of delta-pz, not total kinetic-energy cooling/heating. Collection can increase
runtime and storage. The [technical reference](../docs/HDF5_OUTPUT_STRUCTURE.md#collision-diagnostics)
explains sampling, units and limitations.

Supported FEM reaction space-charge runs can record kinetic, pair and induced
energy components in joules. Their subtotal excludes applied fields, collisions
and reactions and is not total system energy. No time-resolved SC field is stored.
See [space charge](space-charge.md).

Reaction-enabled files contain sampled species changes and a reduced initial
reaction table. They do not contain a complete reaction-event history. Use the
embedded mechanism for complete rate laws and partners. The `reaction_summary_v1`
metadata records base coefficients, units, concentration orders and model names;
legacy fields use explicit NaN/0 sentinels where their old representation is
inapplicable. See the technical reference before using those fields. Experimental CUDA batch reaction counters omit CUDA batch events and
cannot be used as complete reaction totals.

## Preserve inputs and context

`/metadata/reproducibility/input_blobs/` contains the original configuration and
selected species/reaction database bytes when embedded, with filenames and statuses.
`input_hash/` records SHA-256 identities. Corrected database overrides select those
physical databases before loading. The original configuration file can therefore
name a different database from the effective command-line choice.

`/metadata/config/config_json` and the adjacent `.config.json` file are partial
snapshots of the original JSON with applied database selections and configuration
overrides. Supported `--set` assignments and dedicated configuration flags record
their applied values in both snapshots. They do not contain all runtime settings,
defaults or resolved paths. Preserve the command line, inputs
and software identity as well. Model descriptions and selected runtime values are
recorded separately; a GPU request flag does not establish that work ran on a GPU.

### External input embedding

Field files are referenced and hashed by default. `output.embed_field_arrays=true`
can embed their entire external HDF5 bytes; it does not turn them into trajectory
arrays. `ICARION_HDF5_MAX_EMBED_BYTES` limits each embedded file. Check embedding
statuses before treating a file as self-contained. Native FEM files and standalone
FieldSolver outputs retain their own artifact contracts and provenance.
A trajectory file is not automatically restartable.

Optional annotations preserve a human note and its hash under
`/metadata/annotations/`. Add them with mutually exclusive `--note` or `--note-file`;
CLI notes override configured notes and do not replace scientific provenance.
Standalone IPM and other collision tables have separate formats; see
[interaction-potential precomputation](ipm-precomputation.md).
