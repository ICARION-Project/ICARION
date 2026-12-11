# Straight-Sided P2 Tetrahedral FEM

The `fem_tet` backend accepts:

```json
{
  "backend": "fem_tet",
  "element_order": 2
}
```

`element_order` defaults to `1`; accepted values are `1` and `2`.

P2 uses a quadratic potential basis on straight-sided linear tetrahedral
geometry. It adds one global potential DOF per unique undirected mesh edge and
evaluates the electric field directly as the analytical gradient of the
quadratic potential inside the original containing tetrahedron.

P2 supports imported linear Gmsh tetrahedral meshes with constant Dirichlet
and Neumann physical-group boundaries and prescribed-charge floating
conductors. Constant Neumann data is integrated exactly over the quadratic
triangle basis. Every vertex and edge DOF on one floating conductor is mapped
to a shared equipotential unknown, with the prescribed net charge applied to
that reduced equation. Distinct non-overlapping floating groups are supported;
overlap with a fixed-potential group or another floating group is rejected.
P1 retains its existing Dirichlet, Neumann and floating behavior.

The P2 linear solver uses conjugate gradients with `jacobi` (default) or `none`
preconditioning:

```json
{
  "numerics": {
    "tolerance": 1e-8,
    "max_iterations": 20000,
    "preconditioner": "jacobi",
    "maximum_dofs": 500000,
    "maximum_matrix_bytes": 8000000000
  }
}
```

The optional resource limits abort before sparse-matrix allocation. They never
downgrade the requested element order.
