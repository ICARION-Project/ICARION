# Choose and run an ICARION example

The examples illustrate ion transport, trapping, collisions, reactions and field
calculation. They are starting configurations, not calibrated instrument models.
Choose a case with the fields, gas conditions and collision model needed for your
experiment, then check its numerical convergence before interpreting an observable.

## Start with a short drift calculation

From the source root, with a CPU build and the supplied databases:

```bash
./build/src/icarion_main examples/ims/ims_basic.json --dry-run
./build/src/icarion_main examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir ./results/example-check
```

This explicitly shortened run propagates 1000 ions for three base timesteps.
It checks startup and HDF5 output, not mobility or arrival-time accuracy. The
unchanged configuration runs for 1 ms with HSS collisions in helium, through a
drift region and a detection region. Its normal output is
`results/ims/ims_trajectories.h5`.

The short command writes `results/example-check/ims_trajectories.h5` and its
adjacent `ims_trajectories.config.json` snapshot. Check the process status and
`/metadata/completion/success=1` before analysis. A configuration check does not
open every field artifact, generate an ion cloud or run preprocessing.
See [CLI checks](../rtd/cli-reference.md#check-inputs-before-a-run) and
[output files](../rtd/output-files.md).

Full and Core-only CPU builds can run analytical-field trajectories and supported
Cartesian FieldArrays. Field generation and preprocessing require Full. GPU paths
are experimental; do not infer model support or equivalent results from an example's
GPU switch. Use the restrictions in the [build guide](../docs/PACKAGING.md).

## Choose an instrument or transport model

Run a trajectory input from the source root with
`./build/src/icarion_main examples/<directory>/<file>.json`. Most older inputs
resolve output and FieldArray paths from that working directory. Database and
ion-cloud paths are resolved relative to their configuration. Inputs using
`path_base: "config"` also make output and FieldArray paths configuration-relative.
Use a new `--output-dir` to retain earlier results; it does not relocate field inputs.

| Directory and input | Physical system and selected model | Output and interpretation |
| --- | --- | --- |
| `ims/ims_basic.json` | Two-region drift, 500 H3O+ and 500 26DTBPH+ ions, HSS in He | `results/ims/ims_trajectories.h5`; inspect drift and actual plane crossings before estimating mobility |
| `ims/ims_tims_basic.json` | TIMS axial field ramp opposed by flowing N2, RF confinement, HSS with a bounded multiple-event collision mode | `results/ims/ims_tims_trajectories.h5`; examine ejection times/voltages and collision/timestep convergence |
| `lqit/lqit_basic.json` | Analytical linear trap, ReserpineH+, 620 V RF at 1 MHz, N2 buffer gas and axial DC | `results/lqit/lqit_trajectories.h5`; inspect confinement, losses and secular motion; RF amplitude conventions matter |
| `quadrupole/quadrupole_basic.json` | Analytical RF quadrupole with axial DC, collisionless CaffeineH+ | `results/quadrupole/quadrupole_trajectories.h5`; beam transport, not a measured resolution curve |
| `quadrupole/quadrupole_selective_two_species.json` | RF/DC mass-filter illustration with H3O+ and ReserpineH+, no collisions | `results/quadrupole/quadrupole_selective_two_species.h5`; compare survival and transmitted populations |
| `tof/tof_basic.json` | Analytical acceleration region and drift tube, two collisionless species | `results/tof/tof_trajectories.h5`; estimate arrival at a selected detector plane |
| `tof/tof_reflectron.json` | Piecewise drift/mirror regions and an offset beam, no collisions | `results/tof/tof_reflectron_trajectories.h5`; examine domain transfers and reflected trajectories before assigning time focusing |
| `orbitrap/orbitrap_basic.json` | Analytical electrostatic Orbitrap field, two ions, collisionless RK45 | `results/orbitrap/orbitrap_trajectories.h5`; oscillation analysis needs adequate duration and careful treatment of sampling times |
| `fticr/fticr_basic.json` | Analytical trapping field and 7 T magnetic field, collisionless RK4 | `results/fticr/fticr_trajectories.h5`; cyclotron-frequency analysis requires timestep and output-cadence checks |

These trajectory categories can use Full or Core-only CPU builds. They need the
supplied `data/species_database_v1.json`; configurations without an explicit database
path use the loader's global fallback search. Keep the data tree available rather
than copying an isolated JSON file. Analytical electrode models do not reconstruct
a real instrument's fringe fields or conductor surfaces.

## Collisions, gas mixtures and reactions

The following inputs use analytical fields and can run in either CPU build mode:

| Input | Models and additional input | What to examine |
| --- | --- | --- |
| `ims/ims_multi_gas_air.json` | HSS in an N2/O2/Ar mixture; reactions enabled with the supplied fallback mechanism | `results/multi_gas_air/trajectories.h5`; species populations and mixture settings, not a complete air-chemistry model |
| `ims/ims_gr_hss_basic.json` | Online GR-HSS in He, rigid molecular geometry files from the species database and built-in Mantina-2009 parameters | `results/ims_gr_hss_basic/trajectories.h5`; geometry and collision convergence; not automatic agreement with measured CCS |
| `ims/ims_ipm_basic.json` | InteractionPotentialModel in He with bundled H3O+ offline samples under `data/molecules/precomputed_ipm/` | `results/ims_ipm_basic/trajectories.h5`; check table coverage and provenance before transport interpretation |
| `reactions/reaction_demo.json` | HSS in a He/Pentanal mixture with reactions enabled | `results/reaction_demo/reaction_demo_trajectory.h5`; inspect the actual loaded mechanism and populations |

The reaction example uses the global fallback `data/reactions_database_v1.json`.
That file includes several first-order, mixture-dependent and temperature-dependent
channels. The example title names H3O+ to PentanalH+, but the run is not an isolated
single-channel bimolecular experiment. All reactant/product species must exist in
the species database. See [reactions](../rtd/reactions.md) before selecting a mechanism.
A short run with no observed events does not establish zero reaction probability.

The bundled IPM tables are demonstration data. The source-checkout helper
`tools/generate_ipm_example_samples.sh` invokes `interaction_potential_precompute`
to regenerate them. This is a separate, potentially expensive calculation; the
small helper defaults do not establish production table convergence. See the
[IPM precomputation guide](../rtd/ipm-precomputation.md).

## Waveforms and output diagnostics

`waveforms/` contains `linear_voltage_ramp.json`, `frequency_chirp.json`,
`amplitude_modulation.json`, `arbitrary_waveform.json`,
`exponential_pressure_control.json` and `reusable_waveforms.json`. They illustrate
voltage ramps, changing RF frequency/amplitude, tabulated signals, a pressure/RF
schedule and named waveform reuse. They use analytical fields and supported CPU
trajectory paths. Their configured durations range from 2 to 10 ms and can require
many steps. See [waveform integration](../rtd/waveform-time-integration.md), and
check both integration and output cadence before interpreting modulation or spectra.

Most waveform inputs write `results/waveform_outputs/trajectories.h5`; the pressure
example writes `exponential_pressure.h5` in that directory. Use separate output
folders to avoid overwriting runs. Gas-temperature/pressure schedules and field
waveforms must be interpreted according to their respective configured units.

`ims/ims_output_diagnostics_minimal.json` uses HSS, minimal trajectory output and
sampled collision events. Its output is
`results/ims_output_diagnostics/ims_output_diagnostics.h5`. It does not contain the
full position/velocity history required by ordinary trajectory plots. Sampled
events are not a complete collision history; consult [output modes](../rtd/output-files.md).

## Field files, imported clouds and generated examples

The three imported-field IMS inputs use `field_arrays/dc_axial_unit.h5`.
Generate the required maps from the source or a writable copy of the example tree:

```bash
python3 examples/field_arrays/create_example_field_array.py
./build/src/icarion_main examples/ims/ims_with_field_array.json
./build/src/icarion_main examples/ims/ims_field_array_time_varying.json
./build/src/icarion_main examples/ims/ims_field_array_multi_domain.json
```

The generator requires NumPy and h5py. It writes versioned FieldArray files with
explicit axes, SI units, component names, valid masks and analytical checks. A failed
check returns a nonzero process status. Its other maps are `uniform_field.h5`
(Ez=1000 V/m) and `linear_gradient.h5` (Ex=1000*x, Ey=500*y, Ez=0 V/m).
They are examples of analytical data, not numerical electrode solves.

The DC map has `Ez=20 V/m` and `phi=-20*z V`: a multiplier of one gives a 1 V
potential drop across 50 mm. The runtime multiplies the stored map directly;
there is no hidden normalization. The static example uses `DC.axial_V=2000` for
40000 V/m (400 V/cm). The time-dependent example uses 2500 for 50000 V/m DC plus
500*cos(2*pi*1e6*t) for an axial modulation of +/-10000 V/m. This is axial
modulation, not transverse focusing. The two-domain example uses Constant
multipliers 3000 and 1500 for 60000 and 30000 V/m. These multipliers scale a
50 mm reference map; they are not separate electrode assignments for each 25 mm
transport domain. Both multi-domain regions are collisionless, so this example
illustrates transport rather than mobility separation.

The map covers x/y=-15..15 mm and z=-5..55 mm. This exceeds the transport cylinder
and gives RK4 queries room near a domain exit. It represents a continued uniform
analytical field, not physical conductors. New ensembles, timestep choices or
geometries still require checking numerical support. See [FieldArray scaling and
support](../docs/FIELD_ARRAY_FORMAT.md).

`ims/ims_basic_ion_cloud_file.json` loads the supplied
`ion_clouds/default_cloud.json`: one H3O+ at (0,0,1 mm), initially moving at
100 m/s along z. It provides individual particle states instead of a generated
cloud; its normal output is `results/ims/ims_trajectories.h5` and can overwrite
the basic IMS result. Choose a separate `--output-dir` for comparisons.

For generated electrode fields, begin with the
[small end-to-end example](fieldsolver/end_to_end/README.md) or
[FieldSolver guide](fieldsolver/README.md). Full is required. The ring-stack
`ims_with_fieldsolver_preprocessing.json` runs its solve and ten-ion trajectory
using a refined export grid with supported initial interpolation stencils.
The source-only `tools/generate_twims_ring_array_example.py` creates a repeated
ring-array preprocessing case; generation and a 5 ms default trajectory can be
substantial work. It exercises field composition and transport, not a tuned TWIMS
transmission benchmark.

## Analyze the output

Full trajectory files can be plotted with the supplied analysis tools:

```bash
python3 analysis/plot_trajectories.py --traj results/example-check/ims_trajectories.h5 --out results/example-check/trajectories.png --backend Agg
```

Install the [analysis requirements](https://github.com/ICARION-Project/ICARION/blob/main/requirements-analysis.txt) in a suitable
Python environment. For complete runs, choose the analysis appropriate to the
observable: `arrival_time_distribution.py` for a stated plane,
`reaction_kinetics.py` for species populations, `trap_stability.py` for confinement,
and `spectrum_analysis.py` for TOF or oscillation spectra. Read their `--help` and
[analysis guide](../analysis/README.md); definitions and sampling assumptions differ.
Use the HDF5 species pool to interpret numeric species indices, and inspect
per-ion termination reasons before counting transmission or wall losses.

For parameter studies, retain the authoritative input, effective configuration
snapshot, databases, field files, command and RNG seed. Compare a physical observable
under timestep, field/mesh and output refinements. A visually plausible trajectory
alone does not establish quantitative accuracy.

## Installed examples

Packages include the example input tree under `share/icarion/examples` on Linux
and `examples` in the workflow Windows ZIP. Generated `results/` and example `*.h5`
files are excluded. Data-tree IPM tables are installed separately with the runtime
data. Core-only packages still contain shared examples that require Full.

For a standard Linux installation, the short check is:

```bash
icarion /usr/share/icarion/examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir ./results/example-check
```

To generate and run FieldArray examples from a Linux package, make a writable
project containing both installed resource directories (choose a new destination):

```bash
mkdir ./icarion-example-project
cp -R /usr/share/icarion/examples /usr/share/icarion/data ./icarion-example-project/
cd ./icarion-example-project
python3 examples/field_arrays/create_example_field_array.py
icarion examples/ims/ims_with_field_array.json --output-dir ./results/static-map
```

In a Windows ZIP, copy its `examples` and `data` directories together to a writable
project and use `python` and the package's `bin\icarion.exe`. The generator also
accepts `--output-dir` for a writable destination, but the configuration must name
that destination; it does not rewrite field inputs automatically.

Run from a writable directory and keep explicit resource paths. Some old examples
with cwd-relative `examples/...` field paths need a writable copy with the expected
resource layout. Full installs Geometry Builder/replay tools; other `tools/`,
`validation/` runners and test probes require a complete source checkout.
See [package contents and dependencies](../docs/PACKAGING.md).
