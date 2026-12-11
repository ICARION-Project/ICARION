# Focus an ion beam with an Einzel lens

An Einzel lens changes transverse ion momentum through the fringe fields of a
biased center electrode between two outer electrodes at the same potential.
Positive ions slow on entering a positive center potential and accelerate on
leaving it. Their final kinetic energy depends on the actual potentials at the
injection and observation planes, not only on the electrode voltages.

This example compares the same H3O+ beam in a grounded reference and a +100 V
lens. Use it to compare beam radii, angles and accepted fractions at a stated
plane. A small radius alone does not establish optimal focusing, high transmission
or reduced emittance. A converging beam can have a small radius and a large angular
spread; a narrow surviving subset can also conceal losses.

## Geometry and models

Both solves read [geometry.json](https://github.com/ICARION-Project/ICARION/blob/main/examples/fieldsolver/einzel_lens/geometry.json), a rotational domain of radius
6 mm and length 30 mm. There is no imported mesh or finite-element calculation:
these configurations select the rotational finite-difference backend.

| Wall interval at r=6 mm | Boundary | Grounded reference | Powered lens |
| --- | --- | --- | --- |
| z=0–10 mm | Entrance tube | 0 V | 0 V |
| z=10–12 mm | Gap | Zero normal potential derivative | Same |
| z=12–18 mm | Center lens | 0 V | +100 V |
| z=18–20 mm | Gap | Zero normal potential derivative | Same |
| z=20–30 mm | Exit tube | 0 V | 0 V |

Both axial ends also have zero normal potential derivative; the axis has rotational
symmetry. The gaps are boundary approximations, not resolved dielectrics. End
conditions are not open electrostatic boundaries. Electrode thickness, external
vacuum and three-dimensional solid shapes are not modeled.

| Trajectory / field setting | Value |
| --- | --- |
| Beam | 256 singly charged H3O+ ions from the supplied species database |
| Initial spatial distribution | Uniform cylinder, radius 0.75 mm and length 0.02 mm, centered at z=2 mm |
| Initial velocity | 150 eV along +z, `spread_angle_deg=0.25` |
| Initialization | Seed 42; compare the actual position/velocity/mass/charge/species arrays |
| Integration | CPU RK4, 1 ns base timestep, requested duration 1 µs; save every two steps |
| Collisions, reactions, space charge | Disabled |
| Rotational solve | 61 radial × 181 axial nodes; mean-update tolerance 1e-8 V, relaxation 1.7, at most 50000 iterations |
| Cartesian export | 41×41×181 nodes, x/y=±4 mm and z=0–30 mm; `stored_field` evaluation |
| Transport cylinder | Radius 3 mm and z=1–29 mm, absorbing numerical boundary |
| Analysis plane | z=28 mm; optional target radius 0.6 mm |

Gas metadata required by the IMS domain does not activate collisions when
`NoCollisions` is selected. The transport boundary is not an electrode surface.
The target precedes it by 1 mm to reduce ambiguity when saved states surround a loss.
The run can end early when every ion is inactive.

For complex electrode geometries, the general recommendation remains
[P2 tetrahedral FEM](../../../rtd/fieldsolver-p2.md), with affine mesh geometry and
independent convergence checks. This FD tutorial is not a P1/P2 comparison and does
not override that recommendation.

## Run and retain the results

Use Full with `icarion_main` and its sibling `fieldsolver`, plus the separate
[analysis dependencies](https://github.com/ICARION-Project/ICARION/blob/main/requirements-analysis.txt). No Gmsh mesh generation
is needed. From the source root:

```bash
build/src/icarion_main examples/fieldsolver/einzel_lens/simulation_reference.json --dry-run
build/src/icarion_main examples/fieldsolver/einzel_lens/simulation_lens.json --dry-run
build/src/icarion_main examples/fieldsolver/einzel_lens/simulation_reference.json
build/src/icarion_main examples/fieldsolver/einzel_lens/simulation_lens.json
python3 examples/fieldsolver/einzel_lens/analyze.py
```

Preprocessing solves the appropriate field before each trajectory calculation.
`path_base: "config"` makes the output and field paths configuration-relative.
The intended physical difference between the two runs is the center-electrode
potential. Matching seeds are insufficient: the analysis compares the initial
arrays exactly. Dry-run checks the plan without solving fields or proving that
all artifacts can be loaded.

Outputs are under `examples/fieldsolver/einzel_lens/results/`. Preserve an earlier
run before repeating; the base commands can overwrite its results.

| Output | Meaning |
| --- | --- |
| `reference/field.h5`, `lens/field.h5` | Cartesian potential, field components and valid mask |
| `reference/field_rz.h5`, `lens/field_rz.h5` | Native RZ diagnostic maps |
| `reference/trajectories.h5`, `lens/trajectories.h5` | Full trajectory and initial-ion data |
| `metrics.json` | Initialization checks, crossing statistics and energy diagnostics |
| `reference_crossings.csv`, `lens_crossings.csv` | Interpolated crossing positions, velocities, times, angles and energies |
| `reference_r90_along_z.csv`, `lens_r90_along_z.csv` | Radius quantiles and counts at each plane |
| `figures/01_potential.{png,pdf}` | Rotational potential and wall segments |
| `figures/02_trajectories.{png,pdf}` | Equally scaled XZ projections of a deterministic subset |
| `figures/03_focusing.{png,pdf}` | R90 along z and target-radius distributions |

The supplied [potential](figures/01_potential.png), [trajectory](figures/02_trajectories.png)
and [focusing](figures/03_focusing.png) PNGs illustrate the example. Fresh analysis
writes into `results/figures/`; it does not replace those images. Use the actual
metrics and crossing tables from your run for quantitative comparisons.

Installed packages include the example inputs and analysis tree, but omit generated
example HDF5/results. Use a writable copy with the data/resource layout described
in the [example catalogue](../../README.md#installed-examples). Study and validation
runners require a complete source checkout.

## Interpret crossings and beam metrics

`analyze.py` uses the first forward crossing of each plane. It linearly interpolates
position, velocity and time between saved endpoints and requires both endpoints
to remain active. It prepends the stored initial arrays at t=0 when needed.
This differs from first sampled arrival and from a particle death time. The rule
can omit a crossing beside a loss boundary; it is not exact event localization.

R50, R90 and R95 are quantiles of distance from the optical axis among crossing
ions. They do not subtract the centroid. Transmission is crossing count divided
by injected count. Acceptance within the specified target radius also uses the
injected population. The cumulative radius distribution instead uses crossing
ions. Compare counts and centroids alongside radius quantiles; do not infer
transmission from a normalized radius plot.

The script also reports the angle to +z, kinetic energy and a sampled `K+q*phi`
difference. Radius and angle together describe different aspects of the beam;
no emittance calculation or phase-space optimization is implemented here.
The energy check uses trilinearly interpolated potential, whereas the trajectory
uses separately interpolated stored field components. They need not be exactly
consistent gradients. A mean-update solver tolerance is not a PDE-residual or
trajectory-error bound.

The grounded run supplies a zero-field ballistic reference. In the powered case,
look for deceleration through the center, acceleration on exit, and changes in
radius and angle at the same plane. Equal outer electrode potentials do not force
equal kinetic energy at observation planes with different sampled potentials.
Use numerical values from `metrics.json`, not a figure alone.

## Refine the calculation

The existing source study runs a baseline, separate rotational-grid and Cartesian
export refinements, a halved timestep, and optional center-voltage cases:

```bash
python3 examples/fieldsolver/einzel_lens/run_study.py --icarion build/src/icarion_main --voltages
```

It writes derived configs, logs, fields, trajectories, crossing tables and
`results/study/study.json`/`study.csv`. It refuses an existing output directory;
use `--output-dir` with a new path for another study. Halving the timestep also
changes saved-frame spacing, so that comparison includes crossing interpolation.
This study is more costly than a startup check. The sampled voltages do not prove
an optimum, locate every beam waist or establish particle-number convergence.

For bounded source checks:

```bash
ctest --test-dir build -R FieldSolverEinzelLensExample --output-on-failure
python3 -m pytest validation/scripts/fieldsolver/tests/test_einzel_lens_analysis.py
```

The integration check derives a 16-ion pair and verifies initialization, ballistic
reference, field finiteness, energy consistency, crossings and figures without
requiring a prescribed focusing improvement. Analysis tests cover first/endpoint
crossings, dead ions, nonarrivals and mismatched initial arrays. Neither replaces
mesh/grid/timestep/statistical convergence or comparison with an experiment.
