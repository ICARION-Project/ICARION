# ICARION FieldArray HDF5 format v1.0.0

Cartesian FieldArrays store sampled electric fields for trajectory calculations.
They are distinct from trajectory output, native RZ diagnostics and
[native tetrahedral coefficient artifacts](NATIVE_FEM_ARTIFACT.md).
The root attribute `field_array_format_version = "1.0.0"` identifies this
format; it is separate from the simulation-output `format_version`.

## Required metadata and datasets

Versioned files have the following root string attributes. Values shown as
literals are part of the format contract.

| Attribute | Value |
| --- | --- |
| `icarion_artifact_type` | `field_array` |
| `field_array_format_version` | `1.0.0` |
| `coordinate_system` | `cartesian` |
| `axis_order` | `x,y,z` |
| `storage_order` | `C` |
| `indexing_semantics` | `field[ix,iy,iz]` |
| `units_coordinates` | `m` |
| `units_field` | `V/m` |
| `units_potential` | `V` |
| `electric_field_convention` | `E=-grad(phi)` |
| `validity_semantics` | `valid_mask=1:usable;0:invalid` |
| `invalid_value_semantics` | `NaN where valid_mask=0` |
| `icarion_version`, `git_hash` | Software version and source identity |

| Root dataset | Values and shape | Units attribute | Required? |
| --- | --- | --- | --- |
| `x`, `y`, `z` | Float64 axis vectors of lengths nx, ny, nz | `m` | Yes |
| `Ex`, `Ey`, `Ez` | Float64 arrays of shape [nx,ny,nz] | `V/m` | Yes |
| `valid_mask` | Uint8 array [nx,ny,nz], with values 0 or 1 | — | Yes |
| `phi` | Float64 array [nx,ny,nz] | `V` | Optional; required for potential-gradient interpolation |

Each axis must contain at least two finite, strictly increasing coordinates.
Valid nodes (`valid_mask=1`) must have finite field values and finite potential
when present. Invalid nodes (`valid_mask=0`) contain NaN in all field and
potential arrays. The versioned loader checks metadata, dimensions, axis
validity, mask values and finite/NaN semantics before admitting a field.

External readers index the disk arrays directly:

```python
import h5py

with h5py.File("field.h5") as f:
    ix, iy, iz = 1, 2, 3
    position = (f["x"][ix], f["y"][iy], f["z"][iz])
    field = (f["Ex"][ix, iy, iz], f["Ey"][ix, iy, iz], f["Ez"][ix, iy, iz])
```

Internally, ICARION uses `ix + nx * (iy + ny * iz)`. Writers and loaders convert
between this layout and the documented HDF5 C layout. External tools should
not apply the internal flattening rule to versioned disk arrays.

## Interpolation

A trajectory field term selects `field_evaluation_method`:

- `stored_field` is the default. It trilinearly interpolates `Ex`, `Ey` and
  `Ez` separately. It also interpolates `phi` when present, but its electric
  field is not generally the gradient of that interpolated potential.
- `trilinear_phi_gradient` evaluates `-grad(phi)` from the trilinearly
  interpolated potential. It requires `phi`, uses all eight corner nodes and
  is conservative with respect to that interpolated potential. It does not
  recover the original FEM polynomial from sampled values.

`stored_field` skips corners with exactly zero interpolation weight.
`trilinear_phi_gradient` checks all eight corners, including at a grid face
or node. A corner needed by the selected method must be valid.

For potential-gradient evaluation, every axis interval must be at least
`1e-12` m and the largest-to-smallest spacing ratio on each axis must not exceed
`1e9`. Nonuniform grids within these limits are supported. These numerical
admission checks do not establish sufficient physical resolution.

Checked sampling distinguishes `Valid`, `InvalidField`, `InvalidPosition`,
`OutsideGrid`, `InvalidMask`, `NonFiniteData`, `MissingPotential` and
`InvalidAxisInterval`. An invalid position includes nonfinite coordinates;
missing potential is an error only when the requested operation needs it.
Mesh convergence, Cartesian-grid convergence and trajectory-timestep
convergence must be checked separately.

## Boundary policies

A configured CPU term's `outside_grid_policy` defaults to `error`, including
when it loads an unversioned legacy file. Explicit `zero` contributes
zero only for `OutsideGrid`; it does not suppress invalid-mask, nonfinite-data
or other sampling errors.

Explicit `absorb` terminates an ion when an RK4 electric-field stage or the
calculated endpoint returns `OutsideGrid` or `InvalidMask`. This is a numerical
field-support boundary. It does not establish physical electrode contact.
The last accepted position and velocity are retained. The death time is the
start of the rejected step. The crossing is not localized, and a rejected
trial query does not prove that the continuous trajectory crossed a surface.
The retained state and recorded time depend on the timestep.

An ion that starts a step outside support causes an error. Invalid coordinates,
nonfinite field data, missing required potential and unrelated numerical
failures also remain errors. Only the affected ion is removed for an eligible
numerical crossing; other ions continue.

This policy requires one absorbing domain other than TWIMS, using CPU RK4
without space charge or reactions. GPU integration and native tetrahedral or
ring providers are excluded. The individual integration path replaces batch
RK4 and can increase runtime; OpenMP may still be enabled. An attempted step
that reaches the endpoint uses one additional electric-field evaluation.
The `error` and `zero` paths retain their existing evaluation count and batch
behavior.

The trajectory-output dataset `/ions/field_boundary_status` uses unsigned byte
codes: 0 means no numerical field-boundary termination, 1 means `OutsideGrid`
and 2 means `InvalidMask`. Code 0 includes physical absorption and ions with
no recorded termination, so it is not a general lifecycle classification.

`InvalidMask` concerns the interpolation stencil, even when the query point
itself is vacuum. Valid nodes do not prove that an under-resolved cell contains
no thin electrode between nodes. Conductor membership, available field support
and physical contact must be considered separately.

## Solver metadata and provenance

Optional root metadata includes `source_backend`, `geometry_kind`,
`source_mesh_file`, numerical settings and measured convergence diagnostics.
Missing diagnostic attributes mean unavailable, not zero.
`solver_converged=1` means the backend's stopping criterion passed, not that
the continuum solution or instrument trajectories are accurate.
`solver_algorithm`, `solver_preconditioner` and `solver_stopping_measure`
describe the actual solve. See the [numerical settings and solver metadata](../rtd/fieldsolver.md#numerical-settings)
for the distinction between FD potential updates and FEM algebraic residuals.

FieldSolver Cartesian output additionally stores `/fieldsolver_provenance`
version `1.0.0`, containing the effective configuration and available input
snapshots with source paths and SHA-256 hashes. Imported-mesh solves retain
the mesh bytes. This provenance is not required in every externally supplied
FieldArray, and it does not substitute for native coefficients.
See [replay](../rtd/fieldsolver.md#embedded-inputs-and-replay).

Trajectory output references external field files by path, size, SHA-256 and
available format metadata by default. Keep the artifacts for reruns.
`output.embed_field_arrays: true` requests their exact bytes, subject to
`ICARION_HDF5_MAX_EMBED_BYTES`. Check the recorded embedding status; a request
does not guarantee that a large file was embedded. This setting does not change
the field file format. See [HDF5 output structure](HDF5_OUTPUT_STRUCTURE.md).

The [boundary-policy guide](../rtd/boundary-conditions.md#numerical-field-boundaries)
explains the physical consequences of each policy and distinguishes the separate
snapshot and experimental CUDA helper behavior.

## Legacy files and GPU restrictions

Absence of `field_array_format_version` selects the historical raw-layout
interpretation, assumed SI units and all nodes valid. Unknown explicit
versions are rejected. Cartesian files cannot acquire a native FEM fallback
from sampled values alone.

The experimental GPU upload path accepts only all-valid finite FieldArrays.
Masked fields are rejected before upload; mask-aware CUDA interpolation is
not implemented.

Inspect or convert a legacy file from the repository root:

```bash
python3 tools/convert_field_array_format.py examples/field_arrays/dc_axial_unit.h5
python3 tools/convert_field_array_format.py old.h5 converted_v1.h5
```

The first command inspects a file. The second requires an existing legacy
`old.h5` and writes the converted file; replace these placeholder names with
your own paths.
