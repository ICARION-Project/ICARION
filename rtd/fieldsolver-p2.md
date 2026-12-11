# P2 Tetrahedral FieldSolver

For complex electrode geometries, we strongly recommend `fem_tet` with
`"element_order": 2`. P2 improves the approximation of the electric potential.
It does not remove geometric errors or replace convergence tests.

## Potential approximation and mesh geometry

P1 uses potential values at the four vertices of each tetrahedron. Its potential
is linear within an element and its electric field is constant there. P2 also
uses values at the six edge midpoints. Its potential is quadratic and the
electric field is the direct linear gradient of that potential.

Both methods use straight tetrahedra from supported ASCII Gmsh 2.x meshes.
P2 adds potential unknowns, often called degrees of freedom (DOFs), without
curving the element faces. Refining a faceted approximation of a curved
electrode remains necessary. Curved geometric elements and P3 are not supported.

## Mesh, field grid and timestep

Check three separate approximations for the intended application:

1. Refine the FEM mesh to test the potential and its representation of geometry.
2. If exporting a Cartesian FieldArray, refine its grid independently of the
   mesh. Sampling a solved field on more points does not improve the FEM solve.
3. Reduce the trajectory timestep and check the observables of interest.

The default Cartesian `stored_field` mode interpolates electric-field
components separately. It is not generally the gradient of an interpolated
potential. The alternative `trilinear_phi_gradient` evaluates the negative
gradient of the trilinearly interpolated potential. This is conservative with
respect to that potential, but does not automatically retain the accuracy of
the original P2 solution. For non-affine fields, closed-loop work and trajectory
energy tests can help reveal interpolation error. See the
[FieldArray interpolation contract](../docs/FIELD_ARRAY_FORMAT.md#interpolation).

Direct native evaluation avoids Cartesian resampling and differentiates the
FEM potential itself. It is restricted to the geometry and trajectory
configurations in the [native format specification](../docs/NATIVE_FEM_ARTIFACT.md).
At element faces the potential is continuous, but the field can have different
one-sided values. Native evaluation does not establish arbitrary CAD contact.

## Boundaries and numerical solver

P2 supports prescribed potentials (Dirichlet), outward normal potential
derivatives (Neumann) and floating conductors with prescribed `net_charge_C`.
The tetrahedral problem needs at least one Dirichlet boundary to fix the
potential reference. Basis fields can be solved separately and superposed.
See [Boundary conditions](fieldsolver.md#boundary-conditions).

The sparse system uses conjugate gradient. Public defaults are
`fieldsolver.numerics.tolerance: 1e-6`, `max_iterations: 20000` and
`preconditioner: "jacobi"`; `"none"` is also supported for P2. The tolerance
must satisfy `0 < tolerance < 1`. It compares the residual calculated by the solver with the right-hand side
of the linear equations after boundary constraints have been applied. This
relative recursive residual is not an error bound on the physical field.
Relaxation is unused by P2, although any configured value must satisfy the
shared validator's `0 < relaxation < 2` rule.

Measured residuals, iteration counts and other available diagnostics are
explained in [Solver metadata](fieldsolver.md#solver-metadata). Passing the
stopping test does not establish mesh or trajectory convergence.

## Resources and refinement

P2 adds one unknown per unique mesh edge. Memory and computation therefore
depend on both vertex and edge counts and the sparse matrix structure. Optional
`fieldsolver.numerics.maximum_dofs` and `maximum_matrix_bytes` reject oversized
P2 problems before matrix allocation. They use estimates of problem size and do not
guarantee peak resident memory.

The Geometry Builder supports local refinement boxes with an optional transition
region; see [Geometry construction](fieldsolver.md#geometry-construction).
This is prescribed refinement, not automatic adaptation to an estimated field
error. Use several meshes to test convergence.

When several Cartesian output grids describe the same physical solution, list
them in one solve configuration. The solver calculates the solution once and
samples it on each grid. Sampling time can be substantial for large exports.

## Examples and validation

From the repository root:

```bash
build/src/fieldsolver \
  --config examples/fieldsolver/fem_tet_p2_unit_cube.json
```

The floating-charge example is
`examples/fieldsolver/fem_tet_p2_floating_charge.json`. These examples use
straight tetrahedra and explicitly specified electrical boundaries.

Available tests compare analytical solutions, mesh refinement, floating-charge
conditions, independent scikit-fem calculations and trajectories. Their scope
is described in [Validation](validation.md#fieldsolver-v12-physical-validation).
No P2 label, residual threshold or individual benchmark supplies a universal
instrument-level accuracy bound.
