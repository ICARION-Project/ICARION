# Native tetrahedral field artifact v1.0.0

Native tetrahedral artifacts are distinct from Cartesian FieldArrays. The format
identifier is `icarion-native-tetrahedral-field`, version `1.0.0`. Runtime use is
explicit through `field_evaluation_method: "native_fem"`; legacy files are never
inferred to contain native coefficients. Use this explicit format only for the supported configurations described below.

All coordinates are global Cartesian metres, potential is in volts and field is
in V/m with `E=-grad(phi)`. Geometry order is 1. Potential order is 1 or 2.
P2 means quadratic potential basis functions on straight tetrahedra. The material
model is homogeneous vacuum, relative permittivity 1; volume tags are retained
but do not introduce dielectric interfaces.

| Dataset | Disk type | Shape | Meaning |
| --- | --- | --- | --- |
| `/native_tet/vertices_m` | f64 little endian | N × 3 | Mesh vertices |
| `/native_tet/tetrahedra` | i64 little endian | T × 4 | Zero-based vertex indices |
| `/native_tet/volume_tags` | i32 little endian | T | Physical volume tags |
| `/native_tet/potential_V` | f64 little endian | D | Complete potential coefficients |
| `/native_tet/element_dofs` | u64 little endian | T × 4 or T × 10 | Explicit basis-to-coefficient map |
| `/native_tet/boundary_triangles` | i64 little endian | B × 3 | Complete numerical boundary |
| `/native_tet/boundary_tags` | i32 little endian | B | Physical boundary tags |
| `/native_tet/physical_groups_json` | u8 | bytes | Available tag/name identities |
| `/native_tet/geometry_json` | u8 | bytes | Independent analytic physical geometry |
| `/native_tet/provenance_json` | u8 | bytes | Source, input mesh/config and solve provenance |
| `/manifest_json` | u8 | bytes | Versioned inventory, scalar types, shapes and SHA-256 |

P2 coefficient ordering reuses the existing solver convention: vertices followed
by lexicographically sorted undirected mesh edges. Element DOFs must agree with
that topology. No alternative FEM basis or gradient interpretation is permitted.

Fixed-size root string attributes record `native_fem_format`,
`native_fem_format_version`, `manifest_sha256`, `coordinate_system`,
`units_coordinates`, `units_potential`, `units_field` and
`electric_field_convention`. The manifest records the integrity hash of each listed payload's
raw little-endian bytes. Integrity hashes detect corruption; they are not digital
signatures or evidence of physical validation. The independent physical-geometry
JSON has its own canonical identity. Provenance distinguishes an actual converged
`fem_solve` from explicit `manufactured_reference` diagnostic coefficients.

The writer streams datasets without flattening a second complete mesh and does
not duplicate the raw ASCII input mesh or create Cartesian Ex/Ey/Ez payloads.
It refuses existing output files. An interrupted write may leave an incomplete
file; the reader rejects missing metadata/payloads. Remove or archive that file
explicitly before retrying; there is no implicit overwrite.

The reader validates version, types, shapes, units, hashes, finite coefficients,
connectivity, nondegenerate elements, complete conforming boundary incidence,
boundary ownership and declared surface-deviation budget. Soft/external links,
external dataset storage and virtual datasets are rejected. Default reader admission
limits are 10 million tetrahedra, 5 million vertices, 40 million coefficients,
4 GiB payload, 64 million spatial-index entries and 16 GiB estimated reconstruction workspace. Dataset transfer
buffers are bounded near 64 KiB; required mesh/topology/index structures remain
resident. The workspace bound is an admission estimate, not an RSS measurement.

## Physical geometry and numerical support

The `analytic_physical_mesh_intersection_v1` contract independently
defines spheres, exterior spheres and intersections of orthogonal/parallel
halfspaces (planes, slabs and rotated boxes). Each conductor owns explicit
boundary tags. Other tags are numerical reference boundaries. A reference box
limits availability; it does not define a physical absorber. Generic STEP or
curved geometric-element equivalence is not asserted.

Each conductor facet is checked against an analytic surface-deviation budget.
For a sphere, extrema of radius over the triangle give the directed deviation.
For supported halfspaces, a conservative plane/trim correction bounds deviation.
This is a directed facet-to-reference certificate, not a global Hausdorff,
nonlocal tetrahedron-intersection or arbitrary CAD coverage proof.

A sample is valid only in the intersection of physical vacuum, reference box
and supported tetrahedra. `InsideConductor`, `PhysicalBoundary`,
`VacuumOutsideMesh`, `OutsideReferenceBox`, `InvalidPosition` and `InvalidData`
remain distinct from `ValidVacuum`. An unavailable value is never zero or an
absorbing event. Native containment uses a 64-binary64-epsilon barycentric
roundoff band; this is not a physical gap-filling allowance. Very ill-conditioned
meshes require separate quality review. Gradients at interelement faces have
one-sided FEM traces; locality history can select a different trace. Potential
is continuous; a unique averaged face gradient is not promised.

CPU RK4 contact handling remains a separate geometry operation, with segment
checks to reject trial-stage paths through a conductor. Rejected trials refine;
lookup/data failures propagate. The final analytical contact approach uses a `1e-12` m spatial bracket.
The acceleration-displacement estimate must be at most one percent of that
bracket before the final straight contact approach is accepted. This numerical
criterion is not a guarantee of physical contact accuracy. Native contact additionally requires the final
straight segment to have continuous support in connected tetrahedra. Exact
segment interval checks reject gaps that point-containment roundoff could hide.
A curved CAD-vacuum gap
therefore remains a numerical error, rather than premature facet absorption or
field extrapolation. Contact accuracy needs timestep/geometry convergence.

Native loading requires a full build; core-only builds reject explicit native selection.
Only a single absorbing cylindrical domain on CPU RK4 without SC or reactions
is supported. Existing Constant/DC/RF
superposition is retained; all native terms must share the identical independent
geometry contract. Spatial TWIMS transforms and zero-outside fallback are rejected.
Legacy Cartesian selection and its InvalidMask/OutsideGrid checks are unchanged.
Per-trajectory caches are bounded thread-local lookup hints; provider ownership
invalidates cached element indices. No full-mesh fallback is used by the native
Runtime query.

## Creating and selecting an artifact

The standalone FieldSolver selects this output with `kind: "native_tetrahedral"`
under `fieldsolver.outputs`. Set `backend: "fem_tet"` and choose
`element_order: 1` or `2`. Each output needs an `id`, `path` and
`geometry_contract`; a Cartesian `grid` is forbidden for this output kind.
The physical geometry contract is independently supplied and checked against
the mesh boundary. A solver mesh alone does not provide it.

The geometry JSON uses `contract: "analytic_physical_mesh_intersection_v1"`,
`reference_box_m`, `maximum_conductor_deviation_m`, `reference_boundary_tags`
and `conductors`. Each conductor supplies its `id`, `kind`, owned
`boundary_tags` and geometry parameters. Spheres and exterior spheres use
`center_m` and `radius_m`; halfspace bodies use `planes`. Consult the
[synthetic study](https://github.com/ICARION-Project/ICARION/blob/main/examples/fieldsolver/native_tet/run_synthetic_study.py)
for a complete generated spherical-capacitor configuration, and the
[native example guide](../examples/fieldsolver/native_tet/README.md) for its scope.

In a simulation, explicitly select `field_evaluation_method: "native_fem"`
in a `field_array_terms` entry and retain `outside_grid_policy: "error"`.
The Cartesian `absorb` policy is not available for native providers. An
unavailable native field value remains an error; supported physical contact
is handled by the separate geometry operation described above.

## Manifest and provenance

The manifest also records `geometric_element_order: 1`, `potential_order: 1`
or `2`, `material_model: "homogeneous_vacuum"`, `relative_permittivity: 1`,
`dof_layout: "vertices_then_lexicographic_undirected_edges"`,
`physical_geometry_sha256` and `geometry_deviation_bound_m`. Its `datasets`
object lists the ten `/native_tet` payloads in the table; `/manifest_json`
is checked by the root `manifest_sha256` attribute rather than by a hash of
itself inside the inventory.

Unlike Cartesian and native RZ outputs, this format does not use a
`/fieldsolver_provenance` snapshot group. The JSON provenance and manifest
carry the native source, mesh/config identities and solve diagnostics. The
artifact retains the numerical mesh and coefficients, but not the original
ASCII mesh bytes needed for a byte-for-byte reconstruction of its input file.
See the [FieldSolver guide](../rtd/fieldsolver.md) and
[P2 guide](../rtd/fieldsolver-p2.md) for workflow and convergence requirements.
