# Examples for ion transport and trapping

Choose an example by the physical system and observable you need. The
[example catalogue](../examples/README.md) describes the supplied inputs, models,
outputs and known input problems. Examples illustrate workflows; they do not
establish calibrated instrument performance or general scientific validation.

## First calculation

From the source root with a CPU build:

```bash
./build/src/icarion_main examples/ims/ims_basic.json --dry-run
./build/src/icarion_main examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir ./results/example-check
```

This is an explicitly shortened three-step check with the original 1000-ion
ensemble, HSS collisions and analytical IMS fields. It writes
`results/example-check/ims_trajectories.h5` and a configuration snapshot. It is too
short for mobility or arrival-time analysis. The unchanged input runs for 1 ms.
Check the exit status and [HDF5 completion record](output-files.md#check-completion-before-analysis).
Dry-run checks configuration and the preprocessing plan; it does not establish
that every input exists or that propagation succeeds.

Use [installation](installation.md) for executable locations and dependencies.
Installed Linux examples are under `/usr/share/icarion/examples`; use that absolute
input path with `icarion` and choose a writable `--output-dir`. The Windows ZIP
uses `examples/` beneath its root. Keep the accompanying databases and resource
layout. Field generation/preprocessing needs Full; shared examples are present in
Core-only packages even when their requested features are unavailable.

## Choose a physical calculation

| Research task | Starting input or guide | Models and interpretation |
| --- | --- | --- |
| Drift-tube transport | `examples/ims/ims_basic.json` | Analytical fields and HSS in He; select an arrival plane and check transport convergence |
| Gas-flow trapping and ramped ejection | `examples/ims/ims_tims_basic.json` | TIMS field ramp, flowing N2 and RF confinement; not a calibrated separation |
| RF trapping / mass filtering | `examples/lqit/` and `examples/quadrupole/` | Analytical RF/DC fields; HSS in the trap, collisionless filter examples |
| Flight-time / electrostatic mirror | `examples/tof/` | Collisionless piecewise fields; inspect transfers and actual crossings |
| Electrostatic / magnetic trapping | `examples/orbitrap/` and `examples/fticr/` | Collisionless analytical fields; frequency estimates depend on sampling and integration |
| Molecular collision models | `examples/ims/ims_gr_hss_basic.json`, `ims_ipm_basic.json` | GR-HSS uses molecular geometry; IPM uses bundled offline tables |
| Species conversion | `examples/reactions/reaction_demo.json` | HSS and the loaded fallback reaction mechanism; more channels than its title suggests |
| Voltage and gas schedules | `examples/waveforms/` | Linear, sinusoidal, arbitrary, exponential and named waveforms; see [time integration](waveform-time-integration.md) |
| Reduced output and sampled collision diagnostics | `examples/ims/ims_output_diagnostics_minimal.json` | Minimal output omits full trajectories; sampled events are incomplete by design |
| Geometry → field → trajectories | [End-to-end example](../examples/fieldsolver/end_to_end/README.md) | Small P2 cube workflow, Full plus Gmsh Python dependencies |

The catalogue lists actual output filenames and the additional inputs for each
category. Most analytical-field cases run in either Full or Core-only CPU mode.
Gas pressure in a collisionless example does not enable collisions. Keep the
selected collision model, reaction mechanism and space-charge choice explicit.

The reaction example searches for `data/reactions_database_v1.json`, which contains
several channels and rate laws. Read [reactions](reactions.md) and
[species databases](species-database.md) before interpreting it as chemistry for
an experiment. HDF5 summary rates are not a complete mechanism; units and sentinels
follow the [output contract](output-files.md).

IPM demonstration tables live under `data/molecules/precomputed_ipm/`. They are
included with runtime data, but do not establish convergence for a new ion/gas pair.
See [IPM precomputation](ipm-precomputation.md) for the actual executable and table
requirements. Regeneration is a separate calculation, not part of the introductory run.

## FieldSolver and generated inputs

[FieldSolver examples](../examples/fieldsolver/README.md) explain geometry inputs,
boundary potentials, P1/P2 solves and Cartesian or native fields. For complex
electrode geometries, use the accepted [P2 recommendation](fieldsolver-p2.md),
with independent mesh, export-grid and timestep checks. P2 potential interpolation
does not curve a straight-sided mesh or certify arbitrary CAD contact.

The [Einzel-lens study](../examples/fieldsolver/einzel_lens/README.md) compares a
reference beam and powered lens and includes plane-crossing analysis. The
[native tetrahedral diagnostic](../examples/fieldsolver/native_tet/README.md)
requires a test probe and a source checkout. Neither should be the first startup
check. The source TWIMS ring-array generator creates phase-field preprocessing
inputs; it does not prove transmission for a tuned instrument.

The three imported-field IMS inputs use a generated 1 V / 50 mm reference map.
Run `python3 examples/field_arrays/create_example_field_array.py` from a source or
writable resource root before selecting them. Their actual fields are 40000 V/m
for static transport, 50000 +/-10000 V/m at 1 MHz for axial modulation, and
60000/30000 V/m for the two-domain case. The
[catalogue](../examples/README.md#field-files-imported-clouds-and-generated-examples)
gives complete commands, units, spatial support and scaling conventions.
The cloud-file example uses the supplied one-particle cloud. The ring-stack IMS
preprocessing example uses a refined export grid to retain valid interpolation
support around its initial ensemble. Neither successful startup nor this short
trajectory establishes quantitative transport convergence.

An exported map is a numerical field domain. Its default `error` policy exposes
unsupported queries. Restricted CPU RK4 `absorb` removes an ion at an unsupported
stage or calculated endpoint while retaining the last accepted state and recording
the rejected step's start time; it does not locate a conductor impact. `zero`
does not suppress mask/data errors. Use the supported configurations in
[boundary conditions](boundary-conditions.md), not a boundary-policy change to hide
a missing or insufficient input.

## Inspect and compare results

For a full trajectory file, plot a small subset first:

```bash
python3 analysis/plot_trajectories.py --traj results/example-check/ims_trajectories.h5 --out results/example-check/trajectories.png --backend Agg
```

The [analysis scripts](../analysis/README.md) include arrival-time, reaction-population,
confinement and spectral tools. Install the separate Python analysis requirements.
Check species mappings, termination reasons and output mode before choosing a reader.
Minimal output cannot supply a missing full trajectory history. A spectrum needs a
suitable observation duration and time sampling; an arrival time needs an explicit
plane and sufficient spatial/time resolution.

For controlled comparisons, retain an unchanged baseline, vary one supported
parameter with [CLI overrides](cli-reference.md#change-supported-settings), and
record the effective input, seed and field/database identities. For example:

```bash
./build/src/icarion_main examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --set physics.collision_model=NoCollisions --output-dir ./results/no-collision-check
```

This second three-step run checks selection of a different model. It does not
compare mobilities. Meaningful physical comparisons require adequate run duration,
statistical sampling and numerical convergence.
