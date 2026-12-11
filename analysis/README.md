# Analyze ICARION trajectories and fields

Choose an analysis from the physical question and the recorded output mode.
Trajectory plots, arrival estimates, population counts and spectra answer different
questions. None is automatically equivalent to a detector signal or experimental
observable. Check completion, input identities, model assumptions and sampling before
interpreting a plot. See [the HDF5 contract](../rtd/output-files.md).

## Requirements and a first plot

The supplied scripts use Python with NumPy, h5py and Matplotlib. Some histogram fits
also use SciPy. Install the separate requirements in your chosen Python environment:

```bash
python3 -m pip install -r requirements-analysis.txt
```

Animations additionally need an appropriate Pillow or ffmpeg writer. This source
has no installable analysis console-entry-point package; run the actual scripts.
Binary installations put them under `share/icarion/analysis` on Linux and `analysis`
in the workflow Windows ZIP. Use a writable output directory and explicit paths.
Source-only validation/study runners are not implied by a binary installation.

For a small full-output example from the source root:

```bash
build/src/icarion_main examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir results/analysis-check
python3 analysis/plot_trajectories.py --traj results/analysis-check/ims_trajectories.h5 --out results/analysis-check/trajectories.png --max-ions 20 --backend Agg
python3 analysis/run_report.py --traj results/analysis-check/ims_trajectories.h5 --out results/analysis-check/report.csv
```

This checks interfaces, not mobility or equilibration. Use the input's adequate
physical duration and numerical convergence checks for a scientific measurement.
Full trajectory tools generally need `/trajectory/time`, positions, and species
strings or supported numeric indices with their complete dataset-local pool. Velocity-based tools also need velocities and species masses.
Minimal output does not contain a full particle-history replacement.

## Available tools

Use `python3 analysis/<script>.py --help` for actual arguments. Prefer explicit
`--traj`, `--out` and, where offered, `--out-csv` paths rather than old result filenames.

| Script | Purpose / output | Main requirements and limitations |
| --- | --- | --- |
| `plot_trajectories.py` | Static XY/XZ/3D views | Full positions/time and supported species history; subsampling is visual selection |
| `animate_trajectories.py` | GIF/MP4 projections and optional field-program shading | Full states; writer dependency; colors/display scaling are not detector response |
| `mean_positions.py` | Sampled mean positions | Full states; `--active-only` uses death times using shared birth/death semantics |
| `elimination_histograms.py` | Death-time histograms and geometric loss categories | Full states, death times and domain bounds; categories are inferred, not authoritative termination codes |
| `arrival_time_distribution.py` | Species arrival histograms, optional Gaussian fits/TIMS voltage | Sampled positions and geometry; no continuous crossing interpolation |
| `ims_mobility.py` | K/K0 estimates, per-ion and summary CSVs | Sampled arrivals, geometry, environment and justified drift field |
| `transport_diagnostics.py` | Arrival mean, standard deviation and approximate resolving power | Uses mean/(2.355*standard deviation); a Gaussian-width approximation, not arbitrary peak resolution |
| `thermalization_check.py` | Kinetic second moment and speed/Maxwell overlay | Velocities/masses/environment; no drift/flow subtraction; fixed-mass, approximately zero-drift interpretation only |
| `spectrum_analysis.py` | TOF histogram or coordinate FFT, peaks and metadata | Full states; model-dependent TOF conversion, adequate uniform time sampling or explicit resampling |
| `trap_stability.py` | Final aperture occupancy and radial envelope | Position-based classification; its “survival” is not a lifecycle/death-time population |
| `reaction_kinetics.py` | Stored species counts versus saved time | Full 2D decoded species history; counts include stored inactive IDs, not complete reaction events |
| `collision_diagnostics.py` | Recursive deep-collision dataset counts/mean/min/max CSV | `/analysis/deep_collision`; numerical summaries are dataset-specific, not automatic physical averages |
| `spacecharge_diagnostics.py` | Centroid and RMS coordinate widths versus time | Full selected positions; does not plot pair/induced energy or electrode forces |
| `run_report.py` | Full/minimal file summary and optional CSV | Initial-frame species counts for full output; final activity follows recorded lifecycle |
| `fieldsolver_field_plot.py` | Scalar, vector, slice and line views | Cartesian FieldArrays or rotational RZ files with their masks/units; not native tetrahedral coefficients |
| `fieldsolver_geometry_preview.py` | Rotational geometry or supported imported Gmsh boundary preview | FieldSolver/Geometry JSON and mesh when needed; no general CAD renderer |
| `run_realdata_sweep.py` | Bounded CLI compatibility/log summary over existing outputs | Source development helper; success is not scientific validation |

The shared modules `trajectory`, `physics`, `spectra` and `stability` implement
readers, conversions and definitions; `common` provides compatibility imports.
`fieldsolver_fieldarray_io` handles modern Cartesian data and explicit legacy
buffer layouts. These modules are not additional analysis commands.

## Species, deaths and output compatibility

Numeric species indices must be mapped through the complete pool belonging to the
dataset: `/trajectory/species_pool` or the compact transport group's pool.
`/metadata/species/names` may be filtered and must not substitute for that pool.
Species decoding and mapping validation are shared by the analysis tools and
validation utilities. Supported histories include compatibility strings, numeric-only
full output and compact final-state indices with a complete local pool. Requested
frames are decoded consistently through time-dependent changes. Historical strings
remain usable without a pool; filtered metadata names are never a mapping fallback.
Malformed, missing or out-of-range required mappings reject explicitly. Where strings
and a numeric mapping are both available, the requested identities must agree.

A negative death time denotes no recorded death. Zero is a valid loss time. The
shared activity predicate uses `birth_time <= time < death_time`, with no upper
limit for a negative death sentinel. An ion is active at its birth boundary and
inactive at its death boundary. Active-only means account for recorded delayed
births; historical files without birth data retain the assumption that the selected
ions were already born. A full summary uses the producer's recorded final active count when available.
Compact summaries prefer its explicit final active/born flags. Historical summaries
without these final records use the shared lifecycle predicate at the completion
time, last saved time or compact per-ion clocks, as available. Timestamp-based
reconstruction is not a substitute for recorded final state at an integration boundary.

Elimination categories distinguish active, not-yet-born and terminated particles;
the geometric attribution of a recorded loss remains heuristic. Time-zero losses
are included in loss counts and linear-time data. A logarithmic time axis cannot
represent zero; use the counts/table for that population. This does not turn
position-based occupancy, detector crossings or stored reaction cohorts into
lifecycle-filtered observables. Each analysis retains its stated definition.

Species selection often uses the first stored frame; animation can choose first
or last. That selects a cohort, not necessarily the same chemical species at every
time. For reacting ions, masses/species can change. Do not apply a fixed initial
mass temperature or kinetic-energy interpretation to a changing population.

## Arrival, transmission and mobility

The shared arrival helper selects the first **saved** position satisfying the
axial threshold and radial allowance. With default geometry it uses the end plane
minus `length*tol_frac`; an explicit plane uses that coordinate directly. Radial
allowance is `radius*(1+tol_frac)`. It does not interpolate between frames, require
a forward segment, or apply birth/death masks. An ion already beyond the plane
can be counted at the first saved time. Output stride and initial placement matter.

The [Einzel-lens analysis](../examples/fieldsolver/einzel_lens/README.md#interpret-crossings-and-beam-metrics)
instead interpolates the first forward crossing between two active saved endpoints.
A death time records lifecycle termination according to its model; it is neither
a sampled arrival nor a universal detector crossing. State which definition and
denominator are used. Aperture occupancy, crossing/injected transmission and
crossing-population radius distributions are different quantities.

For a complete drift run, arrival and mobility commands are, for example:

```bash
python3 analysis/arrival_time_distribution.py --traj results/ims/ims_trajectories.h5 --out results/ims/arrival.png --out-csv results/ims/arrival.csv
python3 analysis/ims_mobility.py --traj results/ims/ims_trajectories.h5 --out results/ims/mobility.png --out-csv results/ims/mobility.csv
```

These require arrivals; a short startup file normally cannot supply them.
`ims_mobility` estimates `K=L_used/(E*t)` in m²/(V s), and
`K0=K*(p/p0)*(T0/T)` with p0=101325 Pa and T0=273.15 K. The default effective
length starts at the first saved position, while time is measured on the stored
clock. `full`, `path` and `window20_80` use different distance/time definitions;
path length is not axial drift displacement. Delayed injection, diffusion,
transients, multiple domains and RF/nonuniform fields require a justified estimator.

Field inference prefers E/N and gas number density, then configured voltage/length;
`--field-VM` and `--field-V` override it explicitly. Metadata voltages do not generally
reconstruct a superposed or imported field. Use the actual effective field. A
uniform-field estimate is not a general mobility inversion or calibrated experiment.

## Speeds, energies and spectra

`thermalization_check` calculates `sum(m*v²)/(3*N*kB)`, not the velocity variance
about a mean flow. Directed motion contributes. Its speed histogram uses the last
saved window; a mixed-mass Maxwell overlay uses one selected mass. It does not
establish equilibrium for an arbitrary beam or reacting/lost population. There is
no separate general velocity/energy-distribution CLI in this tree; inspect actual
velocity/mass datasets with a suitable physical selection when needed.

TOF conversion uses `m/z=2*e*V*(t/L)²` in Da/e after division by the atomic mass unit.
It assumes the specified acceleration and flight geometry; arbitrary mirror,
finite acceleration, initial energy and delayed injection do not follow that
simple relation. Frequency analysis takes a mean selected coordinate, removes its
mean, applies a Hann window and reports an uncalibrated FFT amplitude:

```bash
python3 analysis/spectrum_analysis.py --traj results/orbitrap/orbitrap_trajectories.h5 --mode frequency --coordinate z --resample uniform --out results/orbitrap/frequency.png --out-csv results/orbitrap/frequency.csv
```

Nonuniform times reject unless uniform resampling is requested. The sidecar records
sampling statistics, Nyquist frequency and frequency spacing. Averaging coordinates
can cancel incoherent motion; this is not automatically an image-current spectrum.
Observation duration, output cadence and windowing determine the available resolution.

## Reactions, collisions and electrode-response diagnostics

For an actual reaction trajectory with stored string IDs:

```bash
python3 analysis/reaction_kinetics.py --traj results/reaction_demo/reaction_demo_trajectory.h5 --out results/reaction_demo/populations.png --out-csv results/reaction_demo/populations.csv
```

The curves count stored species labels at saved times, including inactive frozen
states. They do not provide event times, residence populations or individual channel
rates. The reaction summary is not a complete mechanism/history. Honor base-rate
units/order/model and NaN/0 legacy sentinels in the [output contract](../rtd/output-files.md).
Experimental GPU batch statistics are incomplete and must not be used as complete
reaction totals. Sampled collision events likewise are not the full collision history.

[FEM electrode-response energy](../examples/fieldsolver/fem_reaction/README.md#energy-and-output)
contains kinetic, pair and induced terms in joules, aligned with recorded time and
active population. Their sum excludes applied-field/collision/reaction energy.
Use the named datasets and recorded force/energy contract; cloud-width plotting
alone does not analyze those terms. Quantitative electrode effects require separate
physical and numerical validation.

## Existing checks

The repository supplies bounded lens and FieldSolver analysis checks plus the
numeric-pool validation-reader regression:

```bash
python3 -m pytest validation/scripts/fieldsolver/tests/test_einzel_lens_analysis.py
python3 tests/integration/test_species_reader.py .
```

These check specified interfaces and methods. They do not establish that every
analysis script supports every output mode or that a successful command validates
its physical interpretation. Retain original inputs/outputs, commands, species pools
and numerical sampling choices with any reported observable.
