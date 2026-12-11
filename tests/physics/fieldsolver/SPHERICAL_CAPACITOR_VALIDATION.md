# Spherical capacitor: static FEM validation

This campaign exercises the production `fieldsolver` executable, generic OCC
geometry builder, P1/P2 tetrahedral solve and strict FieldArray HDF5 reader.
It is a static vacuum Laplace problem, not a space-charge test or an Elmer
comparison. It supplements rather than retroactively changes PV-01--PV-10.

## Reference and numerical contract

Concentric spheres have radii a = 10 mm and b = 20 mm. The inner conductor is
at 1 V and the outer conductor at 0 V. Between them,

```
phi(r) = Vout + (Vin - Vout) * (1/r - 1/b) / (1/a - 1/b)
E(r)   = (Vin - Vout) * position / ((1/a - 1/b) * r^3)
C      = 4*pi*epsilon0 / (1/a - 1/b)
Qinner = C * (Vin - Vout)
```

Both finite boundaries match the reference exactly in the continuum problem.
There is no finite-box approximation to infinity. The mesh, however, uses
straight planar boundary triangles for both P1 and P2. The campaign verifies
that boundary vertices lie on the correct sphere and records the maximum radial
deficit at triangle centroids. This is a geometry diagnostic, not a rigorous
maximum surface-error bound. P2 has quadratic potential, not curved geometry.

The geometry/config SSOT is
[`spherical_capacitor_occ.json`](../../../examples/fieldsolver/geometry_build/spherical_capacitor_occ.json).
The existing origin-based `r_min`/`r_max` geometry selectors identify the two
complete concentric sphere faces here; a mesh-level regression verifies the
actual physical-group radii. This does not claim general radial selection for
off-centre or arbitrary fragmented surfaces.

## Sampling, metrics and gates

The [policy](../../../validation/fieldsolver/spherical_capacitor_policy.json)
declares mesh levels, voltages, sampling and all acceptance thresholds. The
runner derives radii from the geometry spec; it does not maintain a second
geometry definition.

- Sampling spheres: r = 12.5, 15 and 17.5 mm, separated from both boundaries.
- Per sphere: 10 Gauss-Legendre cos(theta) nodes and 20 periodic azimuth nodes;
  solid-angle weights sum to 4*pi. Flux uses `epsilon0*r^2*sum(weight*E_radial)`.
- Opposite latitude rings share small Cartesian HDF5 grids. Each requested
  point must coincide with a valid stored node. Values therefore come from the
  containing production FEM element, without an additional trilinear sampler.
- Field error is solid-angle-weighted relative vector RMS. Transverse leakage
  uses the same analytical field RMS denominator. Potential RMS and maximum
  error are normalized by the applied voltage difference. Reported aggregate
  errors are the worst of the three sampling spheres, not volume norms.
- Charge/capacitance are inferred from interior Gaussian-surface flux, not from
  an independent boundary reaction-force or matrix-charge computation.
- The finest mesh is solved again with 20 x 40 angular samples. The change in
  integrated charge must be below 1% of analytical charge at every radius.
  The refined field metrics are retained as diagnostics too.

Finest-level gates, declared before the first physical run:

| Metric | P1 | P2 |
| --- | ---: | ---: |
| Potential maximum / applied voltage | 1.5% | 0.5% |
| Relative vector field RMS | 5% | 1.5% |
| Relative transverse field RMS | 4% | 1% |
| Relative charge/capacitance error | 2% | 1% |

Potential RMS and field RMS must decrease at every mesh refinement. Log-log
fits over the three finest target sizes must have order >= 1 for potential
and >= 0.5 for field. Fits are empirical, based on requested Gmsh sizes, not a
proof of an ideal theoretical order on arbitrary meshes. Faceting and solution
discretization are both included in the analytical comparison.

## Reproduce

Use the optional geometry/validation dependencies already required by the
FieldSolver validation tools. From the repository root, with a built solver:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 \
  python3 validation/scripts/fieldsolver/run_spherical_capacitor.py \
  --fieldsolver build-release-sc-2ac7a94f/src/fieldsolver \
  --output-dir build/spherical-capacitor-new-run

python3 -m pytest validation/scripts/fieldsolver/tests/test_spherical_capacitor.py -q
```

Choose a new output directory: the runner refuses to overwrite existing
evidence. A missing dependency, invalid/masked sample, failed process or unmet
gate produces failure, not a skipped success. `summary.json` retains per-level
and per-sphere metrics, convergence fits, refined flux results and artifact
hashes. Geometry specs/manifests, meshes, solver configurations, logs, sampling
weights and HDF5 outputs remain alongside it.

The coarse pilot studies are retained locally in
`build/spherical-capacitor-20260930-a` and `-b`. They failed the unchanged P1
field/leakage limits at 1.4 mm and 0.7 mm respectively. Mesh refinement was
extended, not the acceptance thresholds relaxed. The first pilot used larger
Cartesian output products; the ring partitioning preserves the same sample
points and observed metrics while reducing unused output-grid evaluations.

## Completed local campaign (2026-09-30)

`build/spherical-capacitor-20260930-c/summary.json`: **PASS**, all eight grouped
checks passed. Seven target mesh sizes were used for each order: 4, 2.8, 2,
1.4, 1, 0.7 and 0.5 mm. The finest mesh has 182,321 vertices and 1,048,341
tetrahedra. Gmsh version: 4.15.1. This is local evidence, not a hosted CI run.

| Finest-mesh metric (original angular samples) | P1 | P2 |
| --- | ---: | ---: |
| Relative vector field RMS | 4.0046% | 0.09449% |
| Potential maximum / applied voltage | 0.18681% | 0.04059% |
| Relative transverse field RMS | 3.0407% | 0.05831% |
| Relative charge/capacitance error | 0.45871% | 0.05583% |
| Observed potential RMS order (three finest levels) | 1.951 | 1.946 |
| Observed field RMS order (three finest levels) | 1.101 | 2.034 |
| Flux change after doubled angular resolution / analytical charge | 0.39991% | 0.002965% |

At doubled angular resolution the field errors are 3.8954% (P1) and 0.09119%
(P2), and charge errors are 0.11420% and 0.05319%. Thus the denser sampling also
remains within the declared finest-level accuracy bounds. The quadrature-change
test is a sensitivity check, not a rigorous bound on quadrature error. Charge
error is not asserted to decrease monotonically on every mesh; the monotonic
gates apply to potential and field RMS.

The maximum recorded boundary-centroid radial deficits on the finest mesh are
0.06902% of the inner radius and 0.01743% of the outer radius. Geometry error is
included in the reported analytical errors. These results do not establish
surface-field accuracy directly on either electrode, arbitrary-device accuracy,
curved-element support or SC validity.

Evidence identity:

- Summary SHA-256: `623b4b47438fa987e92116e773d53c9470ff357f6a9381c4dc9775b2277da8f7`.
- Production solver SHA-256: `02c8b41e061709944dfb4a8d213155db26a6110776e59d8ea0ccfe100184c556`.
  This is the previously accepted `cdee993e` implementation, unchanged here.
- The summary hashes the new validation source, reference helper, policy,
  geometry inputs and output artifacts. This campaign used uncommitted
  validation additions; it is not a new clean-source full release acceptance.
- Regression checks: **200 Python tests PASS**, including 20 spherical tests;
  existing **FieldSolverContracts CTest PASS**, including FEM-SC contracts.

No productive FEM or SC implementation changes were required. The independent
Elmer comparison remains a separate, unexecuted follow-up.
