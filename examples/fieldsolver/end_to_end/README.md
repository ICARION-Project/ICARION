# Generate geometry, calculate a field and propagate ions

This small example connects a metre-scale unit cube to a ten-ion trajectory run.
The bottom plate is at 0 V, the top at 1 V and the side walls have zero outward
normal potential derivative. The analytical solution is `phi=z` and `Ez=-1 V/m`.
It is an affine workflow check, not a realistic IMS device or a test of P2 accuracy
for curved electrodes.

The trajectory uses HSS collisions in N2 at 300 K and 1 Pa, CPU RK4, no chemical
reactions and no space charge. It integrates for 100 ns with a 1 ns base timestep
and saves every ten steps. The cylinder describing transport lies inside the cube;
it does not redefine the electrode solids.

## Inputs and requirements

Use a Full CPU build, the supplied species database, and the Geometry Builder's
Python `gmsh`/`jsonschema` dependencies. Gmsh may require system GL/GLU libraries.
See [installation requirements](../../../docs/PACKAGING.md#build-requirements).
Core-only rejects this preprocessing workflow, although it can use supported
Cartesian fields generated separately in another configuration.

| Input | Purpose |
| --- | --- |
| `../geometry_build/unit_cube_occ.json` | Defines the cube, mesh size, physical groups and electrode identities |
| `fieldsolver.json` | Selects `fem_tet`, P2 potential, boundary assignments and the small Cartesian export grid |
| `simulation.json` | Runs geometry/field preprocessing, defines the ion ensemble and HSS transport, then loads `results/field.h5` |
| `../../../data/species_database_v1.json` | Defines the H3O+ ion, N2 and associated molecular inputs |

The FieldSolver's geometry input is generated `results/geometry.json`; that file
owns the reference to `results/mesh.msh`. `path_base: "config"` in the solve and
trajectory inputs makes their output/field paths relative to their own files.
Database, geometry and preprocessing references follow their owning configurations.
Using an absolute entry-config filename therefore does not change those outputs.

Copy the example and its referenced resource layout to a writable project before
running from an installed system directory or preserving an older result. A new
`--output-dir` relocates trajectory output only; it does not move preprocessing
outputs or rewrite field inputs. Repeated unmodified runs use the same `results/`.

## Run the complete workflow

From the source root:

```bash
./build/src/icarion_main examples/fieldsolver/end_to_end/simulation.json --dry-run
./build/src/icarion_main examples/fieldsolver/end_to_end/simulation.json
```

Dry-run validates the configuration and preprocessing plan without generating the
mesh, opening every missing artifact or integrating particles. The second command
runs the builder, calculates the P2 field and propagates the original ten ions.
Results are beside the inputs in `examples/fieldsolver/end_to_end/results/`:

| File | Meaning |
| --- | --- |
| `mesh.msh` | Generated straight-sided tetrahedral vacuum mesh |
| `geometry.json` | Electrode/mesh references and named boundary groups |
| `field.h5` | Versioned Cartesian FieldArray, axes, potential, field components, valid mask and FieldSolver provenance |
| `trajectories.h5` | Ion states, time samples, species metadata, completion and input provenance |
| `trajectories.config.json` | Adjacent configuration snapshot for the trajectory command |

This input exports a Cartesian map and uses `trilinear_phi_gradient`; it does not
export or select native tetrahedral runtime evaluation. P2 improves the potential
approximation on an affine mesh, not its geometric curvature. For complex electrodes
we recommend P2, with mesh and export-grid refinement and trajectory convergence.
See the [P2 guide](../../../rtd/fieldsolver-p2.md) and
[native field specification](../../../docs/NATIVE_FEM_ARTIFACT.md) for that separate path.

## Inspect the result

Check exit status and logs first. In a Python environment with h5py, this reads the
actual completion marker and state dimensions without assuming scientific accuracy:

```python
import h5py

with h5py.File("examples/fieldsolver/end_to_end/results/trajectories.h5", "r") as f:
    assert int(f["metadata/completion/success"][()]) == 1
    print("initial ions:", f["ions/initial_species_id"].shape[0])
    print("saved states:", f["trajectory/positions"].shape)
```

The initial-ion count is ten. The field axes are 0.25, 0.5 and 0.75 m in each
coordinate; its exported field should reproduce the stated affine solution within
numerical solver precision. This is not a general field-error acceptance threshold.
To view the ion paths with the separate analysis dependencies:

```bash
python3 analysis/plot_trajectories.py --traj examples/fieldsolver/end_to_end/results/trajectories.h5 --out examples/fieldsolver/end_to_end/results/trajectories.png --backend Agg
```

The short thermal ensemble is useful for checking the workflow. It cannot provide
a measured mobility, a transmission curve or a meaningful oscillation spectrum.
Read [output definitions](../../../rtd/output-files.md) before interpreting species
indices, sampled diagnostics, termination reasons or reaction metadata.

## Numerical support and physical contact

The map must cover all required interpolation queries. This input uses the default
`error` policy: an unsupported query stops the calculation. An invalid mask concerns
the interpolation stencil and does not by itself identify a conductor surface.
An analytical transport cylinder also does not imply contact with the mesh electrodes.

The optional Cartesian `absorb` policy is restricted to the CPU RK4 configurations
in [boundary conditions](../../../rtd/boundary-conditions.md). A failed stage or
calculated endpoint retains the ion's last accepted position/velocity and records
the rejected step's start time. It does not locate the crossing and depends on the
timestep. Invalid starts and corrupt field data remain errors. No exact physical
conductor contact is claimed by this Cartesian example. Supported native contact
is a separate geometry-aware path with its own restrictions.

`trilinear_phi_gradient` is conservative with respect to the interpolated potential.
It need not reproduce a non-affine P2 solution exactly. The default `stored_field`
mode interpolates the stored components separately and is not generally conservative.
For another geometry refine mesh, export grid and timestep independently and test
the intended observable; a large step can miss a physical obstacle.

## Run only the geometry and field stages

From the source root, using the same inputs and output paths:

```bash
python3 tools/fieldsolver_geometry_build.py examples/fieldsolver/geometry_build/unit_cube_occ.json --mesh-output examples/fieldsolver/end_to_end/results/mesh.msh --geometry-output examples/fieldsolver/end_to_end/results/geometry.json
./build/src/fieldsolver --config examples/fieldsolver/end_to_end/fieldsolver.json
```

The installed Full builder is also available as `icarion-fieldsolver-geometry-build`;
use installed or writable project paths rather than assuming a source-tree `tools/`
directory exists. Electrode potential assignments remain in `fieldsolver.json`.
No external CAD file or general surface-contact certification is implied.

## Preserve or replay the field

By default, trajectory provenance references the external field by path, size and
SHA-256. Retain `results/field.h5`. Setting `output.embed_field_arrays=true` embeds
its bytes and FieldSolver provenance, subject to `ICARION_HDF5_MAX_EMBED_BYTES`;
inspect each blob's recorded status rather than assuming embedding succeeded.

The Full replay tool requires h5py. Choose a destination that does not exist:

```bash
python3 tools/fieldsolver_replay.py examples/fieldsolver/end_to_end/results/field.h5 --output-dir /tmp/icarion-field-replay
./build/src/fieldsolver --config /tmp/icarion-field-replay/fieldsolver.json
```

Replay verifies embedded input hashes and rewrites extracted mesh/output paths.
It does not execute an embedded geometry builder. These replay commands are for
field reproduction, not a second ion simulation. See the [FieldSolver reference](../../../rtd/fieldsolver.md)
and [package layout](../../../docs/PACKAGING.md) for input provenance and installed tool locations.
