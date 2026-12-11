# Evaluate solved tetrahedral fields directly

Native tetrahedral evaluation differentiates the solved FEM potential inside its
mesh. It avoids exporting and interpolating a second Cartesian grid. P1 has a
linear potential and constant electric field within each tetrahedron; P2 has a
quadratic potential and linear electric field. Both use affine, straight-sided
tetrahedra. P2 does not curve a faceted electrode boundary.

Cartesian FieldArrays remain useful for other supported workflows. Their
`stored_field` mode interpolates components separately; `trilinear_phi_gradient`
is the gradient of an interpolated scalar potential. Neither generally reproduces
a non-affine P2 field exactly. Native evaluation removes that resampling error,
but not FEM, geometry or timestep error. For complex electrode geometries,
retain the [P2 recommendation and convergence checks](../../../rtd/fieldsolver-p2.md).

## Spherical-capacitor diagnostic

The supplied `run_synthetic_study.py` generates a vacuum shell with inner radius
10 mm at 1 V and outer radius 20 mm at 0 V. It uses Gmsh/OpenCASCADE spheres and
straight-sided ASCII Gmsh 2.2 meshes. The analytical reference in vacuum is

`phi(r)=0.02/r-1 V`, and `E(x)=0.02*x/|x|³ V/m`, with SI coordinates.

Three requested mesh sizes (8, 5 and 3 mm) are solved with both P1 and P2. The
independent geometry contract defines physical spherical conductors; the mesh
facets approximate those surfaces. The difference matters near the electrodes.

Use Full, Gmsh Python bindings and NumPy, plus the test-only `native_fem_probe`.
From the source root, after configuring the build:

```bash
cmake --build build --target fieldsolver native_fem_probe
python3 examples/fieldsolver/native_tet/run_synthetic_study.py --fieldsolver build/src/fieldsolver --probe build/tests/physics/fieldsolver/native_fem_probe --output /absolute/new-native-study
```

Choose a new writable output directory. This is a separate six-solve diagnostic,
not an introductory startup check or a complete scientific acceptance campaign.
The source script and probe require a source checkout; the probe is not an installed
runtime tool. The example performs no downloads. Primitive sphere construction does
not establish general STEP/CAD import or meshing support.

Each `level_0` through `level_2` contains `shell.msh`, query points, derived P1/P2
solve configs, `native_P1.h5`/`native_P2.h5`, logs and probe JSON. `summary.json`
collects RMS potential/relative-field errors and diagnostic timings. Interior error
statistics use specified vacuum samples; near-surface samples expose classifications
rather than silently replacing unsupported values. Cartesian timing comparisons
use only positions supported by both providers. Their small grid/cache/RK4 loop
measurements are not complete-simulation speedup claims. Workspace budgets are
admission estimates, not measured resident memory guarantees.

## Artifacts and trajectory selection

A standalone `fem_tet` solve creates native output by selecting
`kind: "native_tetrahedral"` and providing the independent supported physical
geometry contract. See the [artifact specification](../../../docs/NATIVE_FEM_ARTIFACT.md#creating-and-selecting-an-artifact)
for the authoritative configuration and format. The artifact contains mesh/topology,
P1/P2 coefficients, physical geometry, provenance and integrity hashes; it is not a
Cartesian `/Ex`/`Ey`/`Ez` file. The writer refuses an existing output path.

Trajectory inputs select that artifact through `field_array_terms` with
`field_evaluation_method: "native_fem"` and the error policy. Only Full, one
absorbing cylindrical domain and CPU RK4 without reactions or space charge are
supported. Existing Constant/DC/RF superposition remains; native terms must share
the same physical geometry. Spatial TWIMS shifts, zero fallback, reflection and
unsupported model combinations are rejected. Coordinates are global Cartesian SI
values; there is no inferred CAD-to-domain transform.

## Physical contact and numerical availability

A valid query must be in physical vacuum, within the reference box and supported
by tetrahedra. Physical metal is rejected even when a mesh tetrahedron overlaps it.
Physical vacuum outside the faceted mesh remains unavailable. Conductor, boundary,
outside-mesh, outside-reference and invalid-data results retain distinct meanings.
Unavailable values are not zero fields or absorbing events.

CPU RK4 finds supported analytical conductor contact as a separate geometry
operation and checks trial paths for tunneling. The final straight contact approach
requires continuous support through connected tetrahedra. Exact segment-interval
checks reject small gaps that point-containment roundoff could admit; the approach
is not restricted to one tetrahedron. A curved physical surface can still leave
unsupported vacuum between it and the facets, causing a clear numerical error.
Do not reinterpret that error as physical absorption. These checks do not prove
physical contact accuracy; refine geometry and timestep for the intended result.

This differs from restricted Cartesian `outside_grid_policy: "absorb"`, which
retains the last accepted state and records the rejected RK4 step's start time
without localizing a conductor impact. See [boundary distinctions](../../../rtd/boundary-conditions.md)
and the [native support contract](../../../docs/NATIVE_FEM_ARTIFACT.md#physical-geometry-and-numerical-support).
Reflection and general curved-element contact are not supplied.

Supported independent conductor geometry consists of analytic spheres and
intersections of orthogonal/parallel halfspaces, including planes, slabs and
rotated boxes. Facet-to-reference deviation bounds are directed certificates,
not a global Hausdorff or arbitrary-CAD coverage certificate. Element-face field
traces need not agree even when the potential is continuous.

## Preserve inputs and interpret output

Retain meshes, derived configs, physical geometry, artifact hashes and probe logs.
Native provenance distinguishes solved FEM coefficients from manufactured diagnostic
coefficients. Hashes establish payload integrity, not physical accuracy. Runtime
trajectories still need completion, species and termination checks according to
[the output contract](../../../rtd/output-files.md).

The generic `tools/fieldsolver_replay.py` extracts `/fieldsolver_provenance` from
Cartesian/RZ outputs. It is not a native-artifact replay command: native provenance
has its own schema. Reproduce the native solve from its retained original inputs
and a new artifact path. Inspect native fields with the supplied probe; ordinary
Cartesian field plotting does not evaluate native coefficients. No unsupported
replay or analysis capability is implied.
