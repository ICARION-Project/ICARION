# Standalone FieldSolver

The standalone FieldSolver calculates electrostatic potential and electric
field maps independently of an ion trajectory simulation.

The vacuum model is Poisson's equation `∇²φ = -ρ/ε₀`, with `E = -∇φ`.
Ordinary electrode solves have no volume charge (`ρ = 0`) and solve Laplace's
equation. The charge-response API supports only the space-charge configurations
described separately; the standalone JSON schema has no option for an arbitrary
charge density.
Time-dependent RF/DC operation scales static electrode basis fields under an
electroquasistatic approximation. This is not full-wave propagation or a
frequency-dependent electromagnetic solve. Dielectric materials are not supported.

The practical workflow is:

1. Define the geometry, using a supported rotational description or the Geometry Builder.
2. Generate or supply the mesh needed by the selected method.
3. Assign electrical boundary conditions in the solve configuration.
4. Calculate the potential and electric field.
5. Export a Cartesian FieldArray, or a supported native artifact.
6. Load the field into a trajectory simulation and check convergence.

```bash
build/src/fieldsolver --config examples/fieldsolver/rotational_segmented.json
```

Installed packages provide the same executable as `fieldsolver`. The command
loads one JSON file, solves the configured boundary value problem, and writes
every entry under `fieldsolver.outputs`.

## Configuration structure

```json
{
  "fieldsolver": {
    "backend": "rotational_symmetric_fd",
    "geometry": {},
    "boundaries": [{"target": "electrode_id", "type": "dirichlet", "potential_V": 0.0}],
    "outputs": [],
    "numerics": {}
  }
}
```

The configuration above shows the structure only. `geometry` and `outputs` must be filled in for a calculation, and the boundary targets must match the geometry. Complete examples are linked below.

The available methods are:

| Backend | Use |
| --- | --- |
| `rotational_symmetric_fd` | Fast axisymmetric electrostatics |
| `rotational_symmetric_fem` | Axisymmetric finite elements on structured or imported triangle meshes |
| `fem_tet`, `element_order: 1` | Lower-order 3D baseline |
| `fem_tet`, `element_order: 2` | Quadratic potential on straight 3D tetrahedra |

For quantitative use, refine the mesh and any Cartesian export grid, then
reduce the trajectory timestep and compare the results for the intended geometry.
For complex electrode geometries, we strongly recommend P2. Its quadratic
potential improves the field approximation, but the mesh faces remain flat.
See the [P2 guide](fieldsolver-p2.md) for the numerical and resource implications.

All FieldSolver backends use the same configuration format and HDF5 writers.
They differ in how they discretize the geometry and solve the equations:

1. Load one FieldSolver config.
2. Resolve geometry, electrodes, boundary groups, and boundary conditions.
3. Load or generate the mesh and discretize the equations with the selected backend.
4. Solve Poisson's equation.
5. Write outputs through the common HDF5 writers.

`rotational_symmetric_fem` uses the same config, resolved boundary conditions,
runner, and output writers as the FD backend. It
builds an internal triangulated RZ mesh from the configured rotational domain
and supports exterior Dirichlet surface boundaries plus natural Neumann
boundaries. It also supports floating potential constraints on exterior RZ
surfaces by solving one shared potential unknown per floating conductor.
Embedded Dirichlet and floating electrodes are supported for the same RZ
primitive definitions as the FD backend by mapping conductor volumes to FEM
mesh nodes. The FEM backend can also solve imported RZ triangle meshes in
ASCII Gmsh 2.x format and map boundary conditions through Gmsh Physical Names.

`fem_tet` uses the same config, resolved boundary conditions, runner, and
Cartesian FieldArray writer for 3D tetrahedral meshes. It supports
ASCII Gmsh 2.x tetra meshes with boundary conditions mapped through Physical
Names, Dirichlet fixed potential boundaries, Neumann normal-derivative
boundaries, and floating potential surface conductors.

The FieldSolver solves electrostatics only. Imported solver meshes use ASCII
Gmsh 2.x. Cartesian FieldArrays are the usual trajectory input; explicit native
tetrahedral evaluation is also available in the restricted configuration
described below. Native RZ files are diagnostics. CAD/STEP files are handled
by the Geometry Builder before solving.

Small analytic examples are available under `examples/fieldsolver/`:
`rotational_parallel_plates_fd.json`, `rotational_parallel_plates_fem.json`,
`fem_tet_unit_cube.json`, and `fem_tet_external_geometry.json`. They are exercised by:

```bash
python3 validation/scripts/fieldsolver/run_fieldsolver_v12_smoke.py
```

Field maps and geometry can be inspected with:

```bash
python3 analysis/fieldsolver_field_plot.py tmp/fieldsolver_examples/fem_tet_unit_cube.h5 --component phi --plane xz
python3 analysis/fieldsolver_geometry_preview.py examples/fieldsolver/fem_tet_unit_cube.json
```

`rotational_einzel_lens_fd.json` provides a three-electrode Einzel lens,
`rotational_lens_stack_fd.json` provides a segmented-wall lens stack,
`rotational_ring_stack_fd.json` uses ten embedded `ring` primitives, and
`fem_tet_quadrupole_rods.json` provides a 3D quadrupole rod example. The
quadrupole mesh is generated first with
`examples/fieldsolver/geometry_build/quadrupole_rods_occ.json`, which creates a
vacuum volume by subtracting four rod cylinders and labels the four separated
rod surfaces as Physical Groups.

Imported 3D FEM geometries may be kept in a separate geometry JSON. The run
config specifies the backend, boundary values, numerics, and outputs. The
geometry file contains the mesh reference and electrode labels:

```json
{
  "source": "inline",
  "type": "imported_mesh",
  "mesh_file": "../meshes/unit_cube_tet.msh",
  "electrodes": [
    {"id": "bottom", "physical_group": "z_min_group"},
    {"id": "top", "physical_group": "z_max_group"}
  ]
}
```

The main FieldSolver config may then use:

```json
"geometry": {
  "source": "file",
  "path": "geometries/unit_cube_imported.json"
}
```

## Geometry construction

For generated 3D meshes, use the Gmsh/OpenCASCADE pre-processing tool:

```bash
python3 tools/fieldsolver_geometry_build.py \
  examples/fieldsolver/geometry_build/unit_cube_occ.json \
  --mesh-output tmp/fieldsolver_geometry_build/unit_cube_occ.msh \
  --geometry-output tmp/fieldsolver_geometry_build/unit_cube_occ.geometry.json
```

Install the Geometry Builder Python dependencies from
`requirements-fieldsolver-geometry.txt` before using this tool.

The tool supports primitive `box`, `cylinder`, `sphere`, and `ellipsoid`
objects, STEP imports for 3D volumes or 2D RZ surfaces, plus `union`,
`difference`, and `intersection` operations. It only generates the mesh and
geometry sidecar; the solver still receives an `imported_mesh`. For 2D RZ STEP
imports, set `mesh.dimension` to `2`; Gmsh `(x, y)` coordinates are interpreted
as FieldSolver `(r, z)`.

### Local mesh refinement

The Geometry Builder's `mesh.refinement_boxes` array can prescribe a smaller
mesh size in selected regions independently of electrode definitions. Each
box supplies `min_m`, `max_m` and `size_m`; optional `transition_m` defaults
to zero. Set `mesh.size_m` for the outside size. The box size must be positive
and no larger than the outside size, and the transition must be nonnegative.
This controls mesh generation before the solve; it is not automatic refinement
based on a calculated error.

## Rotational geometry

A rotationally symmetric domain is defined in cylindrical coordinates:

```json
"geometry": {
  "source": "inline",
  "type": "rotational_symmetric",
  "domain": {
    "r_min_m": 0.0,
    "r_max_m": 0.005,
    "z_min_m": 0.0,
    "z_max_m": 0.05
  },
  "electrodes": [
    {
      "id": "detector",
      "region": {
        "surface": "r_max",
        "z_min_m": 0.02,
        "z_max_m": 0.03
      }
    }
  ]
}
```

Named whole-surface regions are `r_min`, `r_max`, `z_min`, `z_max`, and
`outer_box`. For `r_min_m = 0`, `r_min` is the rotational symmetry axis and is
not a physical boundary. For `r_min_m > 0`, `r_min` is a real inner cylindrical
wall and can carry Dirichlet, Neumann, or floating-potential conditions.

Object-valued `region` entries select physical surface segments:

- `r_min` and `r_max` use axial intervals `z_min_m`/`z_max_m`.
- `z_min` and `z_max` use radial intervals `r_min_m`/`r_max_m`.

Adjacent segments use half-open ownership, e.g. `[z_min_m, z_max_m)`, with a
domain ending segment including the final grid node. Once a surface is
segmented, its segments must cover the complete surface contiguously and without
overlap; this avoids implicit boundary gaps and order-dependent overrides.

Embedded electrodes are optional conductor volumes inside the RZ domain. The
rotational backends support the following primitive definitions:

```json
"embedded_electrodes": [
  {
    "id": "guard_ring",
    "type": "ring",
    "r_min_m": 0.002,
    "r_max_m": 0.003,
    "z_min_m": 0.020,
    "z_max_m": 0.030
  },
  {
    "id": "center_disk",
    "type": "disk",
    "r_min_m": 0.0,
    "r_max_m": 0.002,
    "z_center_m": 0.035,
    "thickness_m": 0.001
  }
]
```

`cylinder` defines a solid coaxial conductor with `r_max_m` plus
`z_min_m`/`z_max_m`; `ring` defines an annular RZ block with
`r_min_m`/`r_max_m` and `z_min_m`/`z_max_m`; `disk` defines a thin axial block
from `z_center_m` and `thickness_m`. Boundaries may target embedded IDs with
`dirichlet` or `floating_potential`. Embedded Neumann conditions, arbitrary
contours, and imported CAD surfaces are not supported as embedded primitives.
The FD backend requires embedded primitives to cover enough radial and
axial grid lines for the selected primitive type; otherwise it fails with a
resolution error instead of silently dropping the electrode.

## Imported RZ Meshes

`rotational_symmetric_fem` may use an imported RZ mesh instead of generating a
structured triangulation:

```json
"geometry": {
  "source": "inline",
  "type": "imported_mesh",
  "mesh_file": "meshes/device_rz.msh",
  "electrodes": [
    {"id": "inlet", "physical_group": "z_min_group"},
    {"id": "outlet", "physical_group": "z_max_group"}
  ]
}
```

The mesh must be ASCII Gmsh 2.x with 2D triangle elements in the RZ plane.
Node coordinates are interpreted as `(r, z, unused)`, with `r >= 0`. Boundary
conditions may target canonical exterior names such as `z_min` or electrode IDs
that resolve to Gmsh Physical Names. Imported meshes are resampled onto the
configured RZ diagnostic grid (`numerics.grid.r_nodes`/`z_nodes`) and can write
both Cartesian FieldArray outputs and `rotational_symmetric_rz` diagnostics.

## Imported 3D Tetrahedral Meshes

`fem_tet` uses an imported 3D tetrahedral mesh:

```json
"geometry": {
  "source": "inline",
  "type": "imported_mesh",
  "mesh_file": "meshes/device_3d.msh",
  "electrodes": [
    {"id": "inlet", "physical_group": "inlet_surface"},
    {"id": "outlet", "physical_group": "outlet_surface"}
  ]
}
```

The mesh must be ASCII Gmsh 2.x with tetrahedron elements for the volume and
triangle elements for physical boundary surfaces. Boundary conditions may target
electrode IDs that resolve to Gmsh Physical Names. The backend writes Cartesian FieldArrays and can also retain coefficients in
a `native_tetrahedral` artifact. `rotational_symmetric_rz` diagnostics are
specific to rotationally symmetric backends.

Set `"element_order": 2` at FieldSolver level to select vertex-plus-edge P2
potential. Geometry remains straight sided. P1 uses a direct constant
elementwise gradient; P2 uses the direct gradient of its quadratic potential.
See [P2 tetrahedral FieldSolver](fieldsolver-p2.md).

Complex geometry declarations can be moved into a separate file:

```json
"geometry": {
  "source": "file",
  "path": "geometry/device.json"
}
```

The path is resolved relative to the main config. Geometry files may define
geometry, electrodes and boundary-group identifiers only. Every solve must
define a nonempty `fieldsolver.boundaries` array in the run configuration,
including during dry-run validation before geometry generation. Electrical
conditions in geometry assets are rejected, even if the run also defines them.
Migrate any legacy geometry-file `boundaries` into the solve configuration;
there is no implicit merge. Outputs likewise remain in the run configuration.

## Boundary conditions

Boundary entries reference an electrode ID, boundary-group ID, or canonical
surface name.

### Fixed potential

```json
{"target": "drive", "type": "dirichlet", "potential_V": 100.0}
```

Dirichlet conditions prescribe the electrode potential.

### Normal derivative (Neumann boundary)

```json
{
  "target": "insulator",
  "type": "neumann",
  "normal_dphi_dn_V_per_m": 0.0
}
```

`normal_dphi_dn_V_per_m` specifies the outward normal derivative of potential,
so the outward electric-field component is its negative. A value of zero
sets zero normal electric field. This condition does not introduce a dielectric
material model. The boundary-value problem must also fix the potential
reference; the tetrahedral solver requires at least one Dirichlet boundary.

### Floating conductor

```json
{
  "target": "detector",
  "type": "floating_potential",
  "constraint": {"kind": "net_charge_C", "value": 0.0}
}
```

A floating conductor is equipotential, but its potential is not prescribed.
The solver determines the common potential from the configured total charge.
Use zero charge for an initially neutral, electrically isolated electrode.

Specify the intended electrical condition for each exterior surface. In the
tetrahedral weak formulation, an unassigned boundary face has the natural
zero-Neumann condition; it does not become an electrode. Rotational surface
partitions must provide the required complete coverage. A detector electrode
is represented by a prescribed potential or a floating-charge constraint
according to its electrical connection, rather than a fourth boundary type.

## Outputs

The solve configuration can request Cartesian fields, native RZ diagnostics
or native tetrahedral coefficients. These are separate HDF5 formats.

### Cartesian Runtime field array

```json
{
  "id": "runtime",
  "kind": "cartesian_field_array",
  "path": "results/runtime_field.h5",
  "grid": {
    "x_min_m": -0.005,
    "x_max_m": 0.005,
    "nx": 21,
    "y_min_m": -0.005,
    "y_max_m": 0.005,
    "ny": 21,
    "z_min_m": 0.0,
    "z_max_m": 0.05,
    "nz": 101
  }
}
```

Explicit `x_m`, `y_m`, and `z_m` arrays may be used instead of
minimum/maximum/count fields. All three explicit axes must contain at least two finite, strictly increasing
coordinates. Do not mix explicit axes with minimum/maximum/count settings.
The [FieldArray specification](../docs/FIELD_ARRAY_FORMAT.md) defines the disk
layout, units, validity mask and interpolation contract.

### Native RZ diagnostic map

```json
{
  "id": "diagnostic",
  "kind": "rotational_symmetric_rz",
  "path": "results/field_rz.h5"
}
```

The diagnostic file stores `r`, `z`, `phi`, `Er`, `Ez` and `valid_mask`, with
the two-dimensional arrays indexed as `[r,z]`. A config may request only this
output; a Cartesian output is not required. It is not the native tetrahedral
format and is not loaded directly by the trajectory Runtime.

### Native tetrahedral coefficients

For `fem_tet`, select `kind: "native_tetrahedral"` and provide an output `id`,
`path` and `geometry_contract`. Do not supply a Cartesian `grid`. The artifact
retains solved coefficients and topology for explicit `native_fem` evaluation.
It also requires an independent supported analytical geometry description;
an arbitrary imported mesh alone is insufficient. See
[Native tetrahedral field artifacts](../docs/NATIVE_FEM_ARTIFACT.md) for the
contract and trajectory restrictions.

## Numerical settings

```json
"numerics": {
  "tolerance": 1e-6,
  "max_iterations": 20000,
  "relaxation": 1.8,
  "preconditioner": "jacobi",
  "grid": {
    "r_nodes": 33,
    "z_nodes": 65
  }
}
```

`r_nodes` and `z_nodes` control the solved grid for FD and the internally
generated RZ FEM mesh. For imported RZ FEM they control the diagnostic
representation, rather than refining the imported mesh. Cartesian output-grid
dimensions control sampling of a solved field and do not refine the solve.

These are the public defaults. All tolerances and iteration limits must be
positive, FEM tolerance must be below one, and the configured relaxation must
satisfy `0 < relaxation < 2`, even for backends that do not use it. Optional
`fieldsolver.numerics.maximum_dofs` and `maximum_matrix_bytes` reject an
oversized P2 problem before matrix allocation. They are admission estimates,
not limits on every allocation or guarantees of peak memory use.

| Backend | Discretization / controls | Stopping tolerance | Iteration / preconditioner | Relaxation |
| --- | --- | --- | --- | --- |
| `rotational_symmetric_fd` | RZ grid (`r_nodes`, `z_nodes`) | Mean absolute potential update, volts; positive | SOR; no configurable preconditioner | Used, strictly `0 < relaxation < 2` |
| `rotational_symmetric_fem` | Linear axisymmetric triangles; structured RZ grid or imported mesh | Relative recursive CG residual; strictly `0 < tolerance < 1` | CG, no preconditioner | Not used |
| `fem_tet` P1 | Linear tetrahedra, imported mesh | Relative recursive CG residual; strictly `0 < tolerance < 1` | CG, no preconditioner | Not used |
| `fem_tet` P2 | Quadratic potential on straight tetrahedra, vertex/edge DOFs | Relative recursive CG residual; strictly `0 < tolerance < 1` | CG; `none` or `jacobi` | Not used |

FEM residuals refer to the reduced linear system after boundary elimination,
not a continuum error bound. Mesh controls refine the solve; Cartesian output
grids only refine sampling. For imported RZ FEM, the numerical RZ grid controls
the diagnostic/sample representation, not the imported mesh. All backends expose
the Dirichlet, Neumann and floating boundary conditions described above, subject
to supported geometry and enough boundary conditions to fix the potential reference. The Runtime
interpolation defaults are unchanged: `stored_field` and `trilinear_phi_gradient`
remain distinct from direct FEM evaluation (see the interpolation discussion below).

### Solver metadata

RZ FEM and Tet FEM use `recursive_residual_l2_relative_to_rhs`. For nonzero
RHS, RZ FEM stops when `||r_recursive||₂ / ||rhs||₂ <= tolerance` in the
assembled reduced system. It scales the RHS by its largest absolute entry
before CG and scales the solution back afterwards; norm evaluation uses
`hypot`, avoiding amplitude-dependent underflow/overflow in the stopping
calculation. There is no absolute tolerance floor. An exactly zero RHS returns
the zero reduced solution without iterations or division by zero. RZ FEM's
nonconvergence exception reports the same relative recursive residual; optional
iteration/residual attributes are omitted because they are not recorded.

`solver_algorithm`, `solver_preconditioner` where applicable, and
`solver_stopping_measure` describe the method actually used. `solver_converged=1`
means the configured algebraic/stopping test passed; failed solves throw instead
of producing a successful artifact. Tet P1/P2 record measured iterations,
recursive residual L2 norms (absolute and relative to RHS), and reduced matrix
nonzeros; total DOFs include fixed nodes and, for P2, edges. A zero-RHS P1 solve
can have zero iterations and zero residual.
Unavailable statistics are omitted: RZ FEM currently does not export measured
iterations/residuals/nonzeros, and P1 has no matrix-storage estimate. Missing
attributes mean unavailable, never zero. The peak-RSS attribute is omitted when
the platform cannot collect it.
FD records its mean update and a
separate maximum discrete PDE residual in V/m²; only FD exports `solver_relaxation`.
The embedded effective configuration omits numerical options that the backend
does not use. The original input snapshot retains those options, but does not
indicate whether they affected the solve.

## Solve once, sample many

All Cartesian outputs in one config share one physical solve. Each output can
request a different grid, and only sampling is repeated.

FieldArray v1 records potential, direct electric-field components, validity,
solver and DOF metadata, source commit, and units. Runtime can scale one map or
compose several basis maps through `field_array_terms`.

## Using the field in a trajectory simulation

`icarion_main` consumes the Cartesian `cartesian_field_array` output through a
domain's `field_array_terms`:

```json
"fields": {
  "field_array_terms": [
    {
      "file": "results/runtime_field.h5",
      "scale_type": "Constant",
      "constant_V": 1.0
    }
  ]
}
```

The Cartesian output grid must cover the region queried by trajectories in
`x`, `y` and `z`, including the interpolation stencils required along their
paths. The file path above is relative to the working directory unless
`path_base: "config"` is selected. The native RZ diagnostic file is intended for inspection and is not loaded
directly by the trajectory Runtime.

Choose the scaling according to how the field was solved:

- A field solved with the final physical electrode voltages already has its
  physical magnitude. Load it with `Constant` and `constant_V: 1.0`.
- A unit voltage basis field may be scaled with `Constant`, `DC_Axial`,
  `DC_Quad`, `DC_Radial`, `RF`, or `TWIMS`. Multiple basis fields can be
  superposed as separate `field_array_terms`.

The explicit two-step workflow is:

```bash
build/src/fieldsolver --config fieldsolver.json
build/src/icarion_main trajectory.json
```

For coupled runs, `icarion_main` can execute FieldSolver configs before the
trajectory setup:

```json
"fieldsolver_preprocessing": {
  "solves": [
    {"config": "../fieldsolver/ims_runtime_fd_fieldsolver.json"}
  ]
}
```

Preprocessing runs the requested solves and writes their configured artifacts.
The trajectory Runtime then loads the selected files through `field_array_terms`.

For travelling-wave IMS, `tools/generate_twims_ring_array_example.py` uses this
path to solve one ring array basis field per phase group and then apply
`scale_type: "TWIMS"` during trajectory integration. The generated trajectory
config also includes the standard analytical `fields.RF` block, so RF
confinement is superposed through the normal Runtime field composition. This
example validates the reproducible preprocessing and field-composition workflow;
instrument stability and transmission still depend on the chosen voltages,
timestep, pressure, and geometry.

Geometry-build specs can also be executed before the solves:

```json
"fieldsolver_preprocessing": {
  "geometry_builds": [
    {
      "spec": "../fieldsolver/geometry_build/unit_cube_occ.json",
      "mesh_output": "../../tmp/fieldsolver_runtime/unit_cube.msh",
      "geometry_output": "../../tmp/fieldsolver_runtime/unit_cube.geometry.json"
    }
  ],
  "solves": [
    {"config": "../fieldsolver/generated_geometry_fieldsolver.json"}
  ]
}
```

For geometry builds, `python_executable` overrides `ICARION_PYTHON`; the
default is `python` on Windows and `python3` on other platforms. An explicit
`tool` overrides `ICARION_FIELDSOLVER_GEOMETRY_BUILD`. Otherwise the program
searches for the installed builder script/wrapper, a PATH command and the
configured source-tree script. Paths in explicit preprocessing entries are
resolved relative to the simulation configuration. The referenced solve
configuration should point `fieldsolver.geometry.path` at `geometry_output`.

## Validation and example

### Portable end-to-end project

`examples/fieldsolver/end_to_end/simulation.json` is a minimal geometry → field
→ trajectory example. Run it with `icarion_main`; the builder spec defines geometry
and electrode identities, the FieldSolver config sets boundary values and output
sampling, and the simulation config specifies transport and field composition.
The smaller transport domain does not duplicate the electrode solids.

Preprocessing is part of the typed `FullConfig`. `--dry-run` and
`--validate-config` validate plan structure and referenced solver syntax without
building meshes or solving. Contents of geometry products explicitly declared by
the plan are checked after construction; builder-spec semantics remain the
Geometry Builder's responsibility. Unknown FieldSolver properties are rejected,
including unsupported material/dielectric properties, rather than ignored.

Set top-level `path_base: "config"` in the simulation and
`fieldsolver.path_base: "config"` in the solve config to resolve field inputs and
outputs relative to their owning config. Omission preserves the legacy
working-directory-relative behavior for these paths. Preprocessing references,
geometry references and database paths remain relative to their configuration files.

### Embedded inputs and replay

Cartesian and native RZ outputs contain `/fieldsolver_provenance` version
`1.0.0`. Native tetrahedral artifacts instead use the manifest and provenance
JSON described in their [format specification](../docs/NATIVE_FEM_ARTIFACT.md).
Its byte datasets include `resolved_config` (effective typed settings, including
defaults and programmatic overrides), original `source_config` when available,
and external `geometry` and `mesh` when used. A generated geometry's builder spec
is retained as `geometry_build_spec` when its source file is still available.
Each dataset has `source_path` and `sha256` attributes. The actual mesh, not the
availability of the builder spec or its original CAD sources, is the solve replay
input. These additional datasets leave the FieldArray-v1 format unchanged.

```bash
python3 tools/fieldsolver_replay.py saved-field.h5 --output-dir /tmp/new-field-replay
build/src/fieldsolver --config /tmp/new-field-replay/fieldsolver.json
```

The destination must be new. Extraction verifies all input hashes and remaps
mesh/output paths without executing embedded scripts. Identical floating-point
results across different compilers or platforms are not guaranteed. Trajectory
outputs reference the field HDF5 by path, size and SHA256 by default; retain that
file for replay. Set `output.embed_field_arrays=true` to embed it, including its
FieldSolver provenance, subject to `ICARION_HDF5_MAX_EMBED_BYTES`. Check the
recorded embedding status. Solver-written field provenance itself is unchanged.
The extraction command above replays a FieldSolver solve; it is not a trajectory
importer. External trajectory-field preflight checks an explicit relocation map,
file hashes, units and provider identities without reconstructing fields or
running a simulation.
See [External input embedding](output-files.md#external-input-embedding).

### Physical validity and stopping diagnostics

These backends solve homogeneous-vacuum electrostatics, not dielectric substrate
polarization or full-wave RF. RF/DC basis composition assumes electroquasistatics.
Rotational native RZ output masks samples inside closed embedded-conductor
extents. Cartesian rotational output additionally masks the corners of every
interpolation cell intersecting a conductor, including thin electrodes between
grid nodes. Invalid samples have `valid_mask=0` and NaN field/potential values.
The conservative mask can remove adjacent vacuum; refine the output grid and
keep transport clear of masked cells. Imported tetrahedral sampling is unchanged.
Neither mask provides continuous particle/surface intersection or automatic
electrode absorption; a large trajectory step can skip an obstacle.

### Cartesian support near electrodes

A valid vacuum position can still have an unavailable Cartesian interpolation
stencil. Both Runtime interpolation methods reject a stencil that requires
masked conductor nodes. `InvalidMask` identifies unavailable field data; it does
not establish that the query position is inside an electrode. It can cause
numerical field-domain absorption only when `outside_grid_policy: "absorb"`
is explicitly selected in a supported configuration. This is separate from
physical contact; see [FieldArray boundary policies](../docs/FIELD_ARRAY_FORMAT.md#boundary-policies). `outside_grid_policy: zero` never overrides a mask error.
Conversely, valid nodes alone do not prove that an imported-mesh Cartesian cell
contains no thin electrode between its nodes. Resolve geometry and field support
separately; a successful interpolation is not a physical vacuum certificate.

For imported tetrahedra, geometry is linearly facetted even when the potential
uses P2 basis functions. Membership in that numerical vacuum mesh is distinct
from membership in the original CAD vacuum. Refining the mesh reduces geometric
approximation error; it does not make every finite mesh coincide with the CAD.
Potential order, mesh geometry refinement and Cartesian export refinement must
be checked separately. An exact CAD-vacuum point outside the supported numerical
mesh has no supported native field value; extrapolation is not a remedy.

Cartesian map axes and query positions use metres in the simulation coordinate
frame, and electric fields use V/m. Assigning a map to a domain does not rotate or
translate its axes. The map does not supply a physical internal-electrode contact
model. The configured domain absorber remains a separate geometry responsibility.

Legacy FieldArrays keep their existing format and interpolation behavior. They
contain sampled fields/potential and optional mesh provenance, not necessarily
solved native coefficients. No automatic native fallback or reinterpretation is
provided. Unavailable stencils remain errors by default. Successful interpolation
elsewhere does not establish exact contact with the original CAD surfaces.

### Explicit native tetrahedral evaluation

A separate `native_tetrahedral` output retains the solved P1/P2 coefficients and
explicit element connectivity. It requires a `geometry_contract` describing the
independent supported analytic physical surfaces. The Runtime selects this
artifact with `field_evaluation_method: "native_fem"` in `field_array_terms`;
legacy Cartesian files are not converted or used as a fallback.

The supported vacuum is the intersection of the physical geometry and numerical
mesh. Physical metal is rejected even if a tetrahedron contains the point.
Physical vacuum outside the mesh remains an error. Quadratic FEM potential does
not imply quadratic geometric boundaries. The first contract supports spheres
and orthogonal/parallel halfspace intersections, not arbitrary STEP guarantees.
Boundary facet deviations are quantified independently of field interpolation.

The CPU trajectory path currently requires one absorbing cylindrical domain,
RK4, no space charge and no reactions. Constant/DC/RF terms retain their existing
scaling. Native terms require identical geometry contracts and forbid spatial
TWIMS shifts and zero-outside fallback. Physical contact localization is separate
from field failure; unsupported curved-surface approaches stop explicitly.

See the [native format specification](../docs/NATIVE_FEM_ARTIFACT.md) and
[native examples](../examples/fieldsolver/native_tet/README.md) for the dataset
contract, diagnostics and the spherical-capacitor study. These examples do
not establish general instrument-level accuracy.

FD `numerics.tolerance` remains the mean absolute potential-update threshold in
volts, not a normalized PDE residual. Outputs record `solver_stopping_measure`,
`solver_mean_potential_update_V`, and
`solver_maximum_pde_residual_V_per_m2` (maximum absolute discrete interior PDE
residual outside constrained nodes). Mesh, output-grid and timestep convergence
must be checked independently. Conservative direct FEM gradients do not imply
conservative componentwise Runtime `stored_field` interpolation; see the
[P2 interpolation discussion](fieldsolver-p2.md).

Validate a config without solving:

```bash
python3 schema/validator.py \
  examples/fieldsolver/rotational_segmented.json
```

See [`examples/fieldsolver/rotational_segmented.json`](https://github.com/ICARION-Project/ICARION/blob/main/examples/fieldsolver/rotational_segmented.json)
for a five-segment outer wall containing driven electrodes, insulators, and a
neutral floating detector.

Current P2 examples are `fem_tet_p2_unit_cube.json` and
`fem_tet_p2_floating_charge.json`.

### Limits of the supported methods

P1/P2 potential order, numerical mesh support and physical contact geometry
are separate properties. Curved geometric elements and general STEP-conforming
contact are not implemented. Existing space-charge models retain their own
free-space or fixed-electrode boundary definitions. Passing a solver's stopping
criterion does not establish continuum or instrument-level accuracy.
