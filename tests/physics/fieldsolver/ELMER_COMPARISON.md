# External Elmer electrostatics comparison

This optional validation campaign compares the production ICARION executable
with **Elmer StatElecSolver**, not with another invocation of ICARION or a Python
re-solve. It covers homogeneous-vacuum static Laplace problems, not SC or RF
wave propagation. Elmer is not a production/runtime dependency.

## Problems and boundary contracts

| Case | Geometry and boundary data | Analytical reference |
| --- | --- | --- |
| Plate | Unit cube; z=0 at 1 V, z=1 at 0 V, zero normal flux on sides | phi=1-z, E=(0,0,1), C=epsilon0 |
| Coaxial | Inner/outer radii 10/20 mm, length 40 mm; inner 1 V, outer 0 V, zero normal flux on end caps | logarithmic potential, radial 1/r field, C=2*pi*epsilon0*L/log(b/a) |
| Spherical | Inner/outer radii 10/20 mm, inner 1 V and outer 0 V | 1/r potential, radial 1/r^2 field, C=4*pi*epsilon0/(1/a-1/b) |

Geometry comes from the existing generic validation builders and the
[spherical geometry example](../../../examples/fieldsolver/geometry_build/spherical_capacitor_occ.json).
Generated ICARION manifests and Elmer SIFs retain the same SI units, permittivity
and physical boundary IDs. Omitted Elmer boundaries are the homogeneous natural
Neumann boundaries; no fictitious infinite-space reference is substituted.

## Two distinct comparisons

1. **Matching mesh, matching order:** ElmerGrid imports the identical linear
   tetrahedral mesh. For P2 it inserts straight-edge midpoint nodes with
   `-increase`; it does not project them onto curved surfaces. ICARION adds its
   P2 edge DOFs internally. Tight solver-parity gates apply at all levels.
2. **Separately generated meshes:** `--external-mesh-scale 0.9` generates Elmer's
   mesh again with 90% of ICARION's requested element size, at every refinement
   level. Both solvers must independently meet the analytical accuracy and
   convergence gates. Cross-mesh differences are retained as diagnostics, not
   subjected to the same-discretization parity tolerance.

Both mesh families use Gmsh/OCC and the same continuum geometry. This is a
second discretization family, not an independent CAD kernel or a comparison
with curved P2 geometry. Analytical references check the combined geometry and
discretization errors that agreement on one mesh alone cannot establish.

## Field evaluation and safeguards

- Elmer independently assembles and solves the electrostatic problem with CG /
  ILU1 and relative linear tolerance 1e-12. ICARION uses its own implementation
  with tolerance 1e-11. Tolerances are not claimed as physical error bounds.
- Elmer exports Float64 binary VTU potential. Its default ASCII output rounded
  coordinates too heavily for strict DOF matching in the exploratory run.
- Imported potential values are matched by coordinates, not node numbering.
  The reader rejects mismatched DOFs, wrong element order, changed tetrahedral
  corner connectivity, non-finite values and missing output.
- Elmer boundary values are derived from the ICARION boundary config and the
  generated geometry manifest, not a second electrode-ID table. A native-mesh
  audit checks that every tagged boundary triangle survives conversion with
  its original physical group. Unsupported nonzero Neumann data are rejected
  by this deliberately limited comparison adapter.
- The existing independent reference evaluator supplies element shape functions
  and differentiates the **Elmer nodal potential**. No scikit-fem/SciPy matrix is
  assembled or solved for these imported results. This evaluator is shared with
  the earlier reference machinery, not a wholly separate third postprocessor.
  Affine and quadratic polynomial tests verify it with renumbered VTU nodes.
- ICARION is sampled at valid stored FieldArray nodes, without trilinear
  interpolation. Elmer's recovered/smoothed nodal electric field is not used.
- Matching-mesh parity excludes ambiguous element-face points: all barycentric
  coordinates must be >=0.02. At least 50% of each sampling surface must remain.
  Analytical accuracy and integrated charge use all original surface samples.
- Flux parity compares the same partial integral over interior-qualified points,
  normalized by analytical full charge. It is distinct from the full-surface
  analytical charge/capacitance check.
- Successful process exit alone is insufficient: completion marker, expected
  VTU and validated nodal data are required. Elmer can exit zero on a failed
  dynamic-library load, which the pilot caught.

The [comparison policy](../../../validation/fieldsolver/elmer_comparison_policy.json)
owns the external gates. Spherical mesh sizes and accuracy limits are reused
from the existing spherical policy. No analytical thresholds are relaxed for
the external solver. Field norms are area-weighted RMS on sampling surfaces,
with the worst surface reported, not whole-volume norms.

Matching-mesh gates: potential difference / applied voltage <=1e-7, relative
field RMS difference <=1e-6, partial flux difference / analytical charge <=1e-6.
Analytical potential/field errors must decrease under refinement for coaxial
and spherical cases; fitted finest-three orders must be >=1 and >=0.5,
respectively. The affine plate solution is exact in both spaces, so roundoff
errors are not required to decrease monotonically.

Capacitance is inferred from Gaussian-surface flux at an applied 1 V, not from
an independent Elmer capacitance-matrix calculation. This is not a floating
electrode, dielectric or external space-charge validation.

## Reproduce locally

The existing default `/home/chsch95/elmerfem/bin/ElmerSolver` is an MPI build
whose MPI runtime is unavailable in this session. The runs instead use the
already available serial build and its matching modules, without changing the
installation or global environment. Explicit paths avoid silently mixing the
serial executable with modules from the MPI installation.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 \
  python3 validation/scripts/fieldsolver/run_elmer_comparison.py \
  --fieldsolver build-release-sc-2ac7a94f/src/fieldsolver \
  --elmergrid /home/chsch95/elmerfem/build_min/elmergrid/src/ElmerGrid \
  --elmersolver /home/chsch95/elmerfem/build_min/fem/src/ElmerSolver \
  --elmer-modules /home/chsch95/elmerfem/build_min/fem/src/modules \
  --output-dir build/elmer-comparison-new-run
```

Repeat with `--external-mesh-scale 0.9` and a different new output directory for
the separate-mesh study. `--cases plate` selects a small subset; the report lists
its actual scope rather than claiming a complete campaign. Existing output
directories are refused so retained evidence cannot be silently overwritten.

Inputs, meshes, SIFs, conversion/solver logs, VTUs, ICARION HDF5 files, metrics
and artifact hashes remain in the output directory. Check `summary.json` and
the process exit code; unavailable Elmer is a failure, not a passing skip.

Source references used for integration: Elmer's `fem/tests/bodyload/test.sif`,
`fem/src/modules/StatElecSolve.F90`, `fem/src/modules/ResultOutputSolve/`,
`fem/src/Load.c` and `elmergrid/src/egnative.c` in the local Elmer checkout.
The [Elmer Models Manual](https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf)
documents the electrostatics model.

## Executed matching-mesh campaign (2026-10-01)

`build/elmer-comparison-20261001-a/summary.json`: **PASS**, 30 solver pairs and
88 grouped checks. Plate and coaxial cases have four mesh levels each; the
sphere has seven, for both P1 and P2. ElmerSolver and ElmerGrid identify as
**26.1-devel, revision 265d94f76, compiled 2026-03-05**. The production ICARION
solver is the unchanged previously accepted `cdee993e` binary.

The largest matching-mesh relative field RMS difference is **2.9864e-10**;
the largest potential difference normalized by voltage is **1.1128e-10**.
This is agreement on the discrete problem, not 10-digit continuum accuracy.

| Finest mesh | ICARION field error | Elmer field error |
| --- | ---: | ---: |
| Plate P1 | 1.964e-11 relative | 4.349e-12 relative |
| Plate P2 | 4.820e-11 relative | 9.634e-12 relative |
| Coaxial P1 | 3.0275% | 3.0275% |
| Coaxial P2 | 0.06378% | 0.06378% |
| Spherical P1 | 4.0046% | 4.0046% |
| Spherical P2 | 0.09449% | 0.09449% |

The subsequent `boundary_audit.json` checks all 30 converted meshes against the
source physical faces, independently of VTU's geometry-ID offsets: **PASS**.
`build/elmer-controls-20261001/summary.json` retains actual normal and reversed
voltage Elmer runs for P1/P2: both normal controls pass and both reversed controls
fail the unchanged field gate as expected. These controls also exercise the
final bridge's native-boundary audit and record the serial core-library hash.

Final Python regression suite: **215 tests PASS**, including 15 external
comparison/import tests. The retained test log is
`build/elmer-controls-20261001/python-tests.log`. No production FEM/SC source
changes or threshold relaxations were required.

## Executed separate-mesh campaign (completed 2026-10-02)

`build/elmer-independent-20261001-a/summary.json`: **PASS**, 30 solver pairs and
58 grouped checks, with the same cases, orders and refinement levels. Elmer's
requested mesh size is 0.9 times ICARION's; all 30 external mesh hashes differ
from their ICARION counterparts. Both solvers pass their analytical accuracy
and convergence gates. Cross-mesh parity is diagnostic only.

| Finest mesh | ICARION field error | Separate-mesh Elmer field error |
| --- | ---: | ---: |
| Plate P1 | 1.964e-11 relative | 5.365e-12 relative |
| Plate P2 | 4.820e-11 relative | 1.092e-11 relative |
| Coaxial P1 | 3.0275% | 2.8237% |
| Coaxial P2 | 0.06378% | 0.05580% |
| Spherical P1 | 4.0046% | 3.8127% |
| Spherical P2 | 0.09449% | 0.07646% |

These are the worst sampling-surface relative RMS field errors against the
analytical solution, not estimates of arbitrary-device accuracy. The finer
external meshes and common Gmsh/OCC geometry must be considered when comparing
the columns.

## Final evidence audit (2026-10-02)

Each campaign's `conversion_audit.json` is **PASS** for all 30 pairs. In addition
to native boundary-face preservation, it checks that the retained SIF's boundary
tags and voltages equal those derived from the geometry manifest and ICARION
configuration. The separate-mesh audit also verifies distinct input mesh hashes.
These retrospective checks do not rerun or replace the retained numerical solves.

SHA-256 identities for the local evidence (paths relative to `build/`):

```text
elmer-comparison-20261001-a/summary.json
15a7c9e6e683ec848ac3a18ef7c44c5a392756bf004660c35813fe0b981dd789
elmer-comparison-20261001-a/conversion_audit.json
0a965273338db64fedf1310e2caf3612ec33dae1a49d1f36e61dbb1646fefd66
elmer-independent-20261001-a/summary.json
3941de0e272eeee68289fabfcd653ced9477b3a7a779906dfc43831256a0fcc7
elmer-independent-20261001-a/conversion_audit.json
6fbe3b93f50123aaa9f50f97ad54e8a79f8fb749fd6a9260f79d59a61cee7b46
elmer-controls-20261001/summary.json
71612e2b77395907927ccd068e7ab1481d5fc53c881801f2fe98172cd9802135
```

These are local runs with uncommitted validation additions. The source hashes
in each summary identify the code actually used; later adapter hardening and
boundary auditing are additional checks, not a reinterpretation of historical
run provenance. They do not constitute a clean-source complete release/package
acceptance, hosted CI run or publication.
