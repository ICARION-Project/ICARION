# Calculate a field and use it for ion trajectories

FieldSolver calculates electrostatic fields from a specified geometry and boundary
conditions. A trajectory calculation then combines that field with the selected
collision, reaction and transport models. Full is required for standalone solves,
geometry preprocessing and native FEM; Core-only can consume supported Cartesian
FieldArrays generated elsewhere.

For a small complete workflow, start with the
[end-to-end cube example](end_to_end/README.md). For beam focusing and plane-crossing
analysis, use the [Einzel-lens study](einzel_lens/README.md). These geometries illustrate
the calculation sequence rather than a calibrated IMS or lens design.

## What the inputs mean

A geometry file identifies the vacuum region and electrode/boundary groups. An
imported mesh adds the numerical tetrahedra and named Gmsh Physical Groups.
Geometry Builder prepares supported primitive/Boolean geometries through Gmsh's
Python interface; it does not establish general CAD or mesh-generation support.
Rotational examples instead define their meridional geometry in JSON.

The FieldSolver configuration selects the backend, assigns electrode potentials
or outward normal potential derivatives and defines field outputs. Geometry and
boundary assignments are separate: a mesh group name does not itself specify a
voltage. Floating-conductor examples prescribe a net charge rather than a fixed
potential. Read the [boundary-condition reference](../../rtd/fieldsolver.md#boundary-conditions)
for the supported combinations.

For complex electrode geometries, **we strongly recommend `fem_tet` with
`element_order: 2`**. P1 uses a linear potential with constant field inside each
tetrahedron; P2 uses a quadratic potential with a linear field. Both use affine,
straight-sided tetrahedra. Curved geometric elements and general CAD contact are
not supplied by P2. See the [P2 guide](../../rtd/fieldsolver-p2.md).

The field output and trajectory input are distinct:

- A Cartesian FieldArray samples the solved field on an export grid. The trajectory
  input names that HDF5 file in `field_array_terms` and supplies its scaling policy.
- A native tetrahedral artifact retains the solved P1/P2 coefficients. Runtime
  `field_evaluation_method: "native_fem"` evaluates that potential directly, under
  the [native geometry/contact restrictions](../../docs/NATIVE_FEM_ARTIFACT.md).
- A native RZ diagnostic is a different representation; exporting one does not
  automatically make an arbitrary trajectory input use it.

Refine the FEM mesh, Cartesian export grid when used, and trajectory timestep
independently. A finer export grid does not improve the original solve. The default
`stored_field` mode interpolates field components; `trilinear_phi_gradient` is the
negative gradient of the interpolated potential, but need not reproduce a
non-affine P2 field exactly. Neither mode alone establishes trajectory accuracy.

## Choose a standalone calculation

From the source root:

```bash
./build/src/fieldsolver --config examples/fieldsolver/fem_tet_unit_cube.json
./build/src/fieldsolver --config examples/fieldsolver/fem_tet_p2_unit_cube.json
```

These miniature P1/P2 inputs use the supplied
[`meshes/unit_cube_tet.msh`](https://github.com/ICARION-Project/ICARION/blob/main/examples/fieldsolver/meshes/unit_cube_tet.msh). Their prescribed 0 V/1 V
plates and insulated sides have `phi=z` and `Ez=-1 V/m`. They write
`tmp/fieldsolver_examples/fem_tet_unit_cube.h5` and
`tmp/fieldsolver_examples/fem_tet_p2_unit_cube.h5`. This affine solution checks the
workflow; it does not compare P1/P2 accuracy for a curved electrode.

| Input | Geometry/model and prerequisite | Output |
| --- | --- | --- |
| `rotational_parallel_plates_fd.json` | Rotational FD unit plates, inline geometry | `tmp/fieldsolver_examples/rotational_parallel_plates_fd.h5`, `rotational_parallel_plates_fd_rz.h5` |
| `rotational_parallel_plates_fem.json` | Rotational FEM unit plates, inline geometry | `tmp/fieldsolver_examples/rotational_parallel_plates_fem.h5`, `rotational_parallel_plates_fem_rz.h5` |
| `fem_tet_external_geometry.json` | Same P1 cube, external `geometries/unit_cube_imported.json` owns its mesh reference | `tmp/fieldsolver_examples/fem_tet_external_geometry.h5` |
| `fem_tet_p2_floating_charge.json` | P2 cube, bottom grounded and top with prescribed net charge | `tmp/fieldsolver_examples/fem_tet_p2_floating_charge.h5`; not the fixed-voltage unit-plate solution |
| `rotational_segmented.json` | Rotational FD with driven, insulating and floating wall segments | Cartesian `examples/fieldsolver/results/runtime_field.h5` and native RZ `field_rz.h5` |
| `rotational_einzel_lens_fd.json` | Rotational FD three-electrode lens | Outputs in `tmp/fieldsolver_examples/`; see exact paths in the input |
| `rotational_lens_stack_fd.json` | Rotational FD segmented lens wall | Outputs in `tmp/fieldsolver_examples/` |
| `rotational_ring_stack_fd.json` | Ten embedded rings and Neumann gaps | Outputs in `tmp/fieldsolver_examples/` |
| `fem_tet_quadrupole_rods.json` | P1 imported vacuum mesh; generate rods first as below | `tmp/fieldsolver_examples/fem_tet_quadrupole_rods.h5` |

All standalone entries use `./build/src/fieldsolver --config <input>`. Repeated runs
can overwrite their output paths. Full installed packages provide `fieldsolver`;
input meshes and JSON examples are shipped, but generated example HDF5 files are not.
Work in a writable copy when a path would point into a system installation.

## Generate an imported mesh

Geometry Builder requires Python `gmsh` and `jsonschema`, with system GL/GLU where
needed by Gmsh. Install the separate geometry requirements described in the
[build guide](../../docs/PACKAGING.md#build-requirements). From a source checkout:

```bash
python3 tools/fieldsolver_geometry_build.py examples/fieldsolver/geometry_build/quadrupole_rods_occ.json --mesh-output tmp/fieldsolver_geometry_build/quadrupole_rods.msh --geometry-output tmp/fieldsolver_geometry_build/quadrupole_rods.geometry.json
./build/src/fieldsolver --config examples/fieldsolver/fem_tet_quadrupole_rods.json
```

The solve references the generated Geometry JSON, which in turn names the mesh.
The rod surfaces receive +100 V on the x pair and -100 V on the y pair; this is a
static field solve, not a time-dependent RF mass-filter trajectory simulation.
Full installs the builder as `icarion-fieldsolver-geometry-build` and also ships its
Python tool. Other source generators/validation runners are not installed with it.

The five specs in `geometry_build/` illustrate a unit cube, a bored cylindrical
ring, a sphere/ellipsoid union, quadrupole rods and a spherical capacitor. They are
supported primitive/operation examples, not evidence for arbitrary imported solids.
Mesh refinement boxes request smaller elements within a global positive size;
requests are not exact element dimensions. See the [geometry and meshing reference](../../rtd/fieldsolver.md).

## Connect fields to trajectories

`examples/ims/ims_with_fieldsolver_preprocessing.json` asks `icarion_main` to solve
`ims_runtime_fd_fieldsolver.json` before loading its Cartesian map:

```bash
./build/src/icarion_main examples/ims/ims_with_fieldsolver_preprocessing.json --dry-run
./build/src/icarion_main examples/ims/ims_with_fieldsolver_preprocessing.json
```

The field stage writes `tmp/fieldsolver_runtime/ims_runtime_fd.h5` and its RZ
map; the trajectory writes
`tmp/fieldsolver_runtime/ims_with_fieldsolver_preprocessing.h5`.
The Cartesian export spans x/y=-10..10 mm with 41 points per axis and z=0..50 mm
with 101 points: 0.5 mm spacing and 169781 nodes. This resolves the original
4 mm transverse export spacing enough to keep valid interpolation stencils around
the unchanged off-axis initial cloud. Conservative invalid masks remain near rings
and outside vacuum. The transport cylinder's bounding box is covered, but its
radius does not certify every point as vacuum: the electrodes occupy part of it.
Do not replace an invalid start with absorption or zero field.

The 61x161 rotational solve grid, potentials, gas conditions and initial cloud are
unchanged. The export has about 617 times the original node count and stores about
5.4 MB of floating-point field/potential arrays plus its mask before HDF5 overhead.
This increases export/memory cost without improving the underlying field solve.
The original 100 ns run is a workflow check; new transport studies need separate
solve/export/timestep refinements. The cube [end-to-end example](end_to_end/README.md)
is another working introduction.

The field is solved at its physical electrode voltages, so its Constant scale is
1.0. Other scale types multiply the stored map; they do not infer a normalization
from its filename. The end-to-end example also includes geometry generation and
uses config-relative output/field paths.

The default Cartesian boundary policy is `error`. Restricted CPU RK4 `absorb` can
remove an ion when a stage or calculated endpoint leaves supported numerical field
space, retaining the last accepted state with the rejected step's start time.
That is numerical field-domain absorption, not a localized conductor contact.
`OutsideGrid` and `InvalidMask` are different support failures; `zero` handles only
the former. Invalid starting positions, corrupt data and unrelated numerical
failures are not absorption events. See [boundary policies](../../rtd/boundary-conditions.md).
The ordinary domain boundary and the map's numerical support need not coincide.

## Larger studies and analysis

The [Einzel-lens workflow](einzel_lens/README.md) generates reference/powered fields,
propagates identical beams and analyzes interpolated target-plane crossings. Its
scripts expose grid and timestep studies; do not substitute a short startup run
for those checks. `tools/generate_twims_ring_array_example.py` creates a 40-ring,
8-phase preprocessing case with HSS in N2, 50 ions and a 5 ms default run. It needs
a source checkout and may be costly. It demonstrates composition and transport,
not tuned TWIMS transmission.

The [native tetrahedral diagnostic](native_tet/README.md) uses test-only
`native_fem_probe` and analytic geometry restrictions. The
[FEM reaction space-charge example](fem_reaction/README.md) is a separate Full-only
P1 induced-wall-response calculation; “reaction” there does not mean chemical
species conversion. Keep its experimental restrictions.

Inspect field axes, units, `valid_mask` and provenance using the
[FieldArray contract](../../docs/FIELD_ARRAY_FORMAT.md). For trajectories, check
completion, species maps, termination reasons and saved cadence before plotting
or extracting crossings. Use the [analysis scripts](../../analysis/README.md) and
case-specific lens analysis. The [spherical-capacitor checks](https://github.com/ICARION-Project/ICARION/blob/main/tests/physics/fieldsolver/SPHERICAL_CAPACITOR_VALIDATION.md)
and optional [Elmer comparison](https://github.com/ICARION-Project/ICARION/blob/main/tests/physics/fieldsolver/ELMER_COMPARISON.md)
are separate source-checkout validation workflows, not prerequisites for every run.
