# FEM space-charge scaling work

The current model performs two linear solves per update and an additional
boundary-sensitivity sum. Current measurements below include that correction;
the older measurements are retained separately as history. Neither establishes
general 10–100k-ion trajectory support.

## Current retained measurements (2026-09-27)

Release build, AMD Ryzen 9 7950X under WSL, one thread, nice 19, three repeats.
Other workstation activity was neither isolated nor stopped. Raw configurations,
meshes, HDF5, timing JSONL, per-process peak RSS and source/binary provenance are
retained locally at `build/sc-performance-20260927-runtime/`. The source was dirty;
`provenance.json` and `source.diff` identify the measured build context. This is
performance evidence, not a clean-source release certificate.

| Mesh nodes / tets | Ions | Median field update, energy off | Additional energy evaluation per saved frame | Peak update-process RSS, energy on |
|---|---:|---:|---:|---:|
| 45 / 100 | 1,000 | 8.62 ms | 4.95 ms | 21.8 MiB |
| 45 / 100 | 3,000 | 60.77 ms | 36.49 ms | 22.6 MiB |
| 45 / 100 | 10,000 | 650.31 ms | 371.90 ms | 26.1 MiB |
| 684 / 2,567 | 10,000 | 721.35 ms | 419.90 ms | 27.7 MiB |

Energy-on and energy-off runs have exactly matching saved fields and states.
Their update timings vary with machine load; differences are not evidence that
enabling diagnostics speeds up force evaluation. Energy computation is timed
separately and performed per saved frame, not per RK stage. Both modes use the
same flat HDF5 append API. JSON includes all repeated timings, medians and ranges.

### Real short trajectory runs

Separate runs use the actual config/factory/SimulationEngine/HDF5 path on the
45-node mesh. They simulate 4 ns from rest in a uniform [0.4,0.6]^3 m positive
H3O+ cloud, grounded external fields, no collisions, seed 42, nominal dt 1 ns.
This is deliberately an inexpensive physical trajectory, not a realistic dense
instrument cloud. Wall times include process startup, setup, integration and
output, but exclude geometry/FieldArray construction. Each configuration ran
three times; energy-on/off trajectories are exactly equal for each repetition.

| Ions | Integrator | Energy off | Energy on | Saved frames |
|---|---|---:|---:|---:|
| 1,000 | RK4 | 0.205 s | 0.229 s | 4 |
| 1,000 | RK45 | 0.168 s | 0.181 s | 2 |
| 10,000 | RK4 | 13.089 s | 14.516 s | 4 |
| 10,000 | RK45 | 10.343 s | 11.194 s | 2 |

Peak process RSS was about 59 MiB or less in these trajectory runs. RK45 takes
fewer saved endpoints on this smooth short fixture; this is not an equal-step or
equal-accuracy speedup claim. It does not measure expensive rejection behavior.
At 10k ions, the observed energy-output overhead is about 11% for RK4 and 8% for
RK45 at this cadence; different output intervals change that overhead.

**Supported statement:** the implementation executes these 1k–10k fixtures with
retained correctness checks and measured costs. It does not establish a generally
practical 10k workload, high-resolution mesh memory limits, long-run accuracy or
100k performance. Direct pairs remain O(N²); scalable large-N support is a
separate algorithmic task, not a prerequisite for a scope-limited release.

Reproduce the complete retained campaign in a NEW directory (Linux `/usr/bin/time`,
Gmsh, NumPy and h5py required; no overwrites):

```sh
cmake --build build --target benchmark_fem_reaction fieldsolver icarion_main -j2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 \
  python3 tools/run_fem_sc_scaling.py \
  --benchmark build/tests/physics/spacecharge/benchmark_fem_reaction \
  --fieldsolver build/src/fieldsolver --icarion build/src/icarion_main \
  --output-dir build/sc-performance-new-run
```

Omit `--icarion` for update-only measurements. `summary.json` is written only
after all requested runs and parity/output checks pass; it is not a release verdict.

## Reproduce the benchmark

Build `benchmark_fem_reaction`, and run the
`examples/fieldsolver/fem_reaction/` example once to create the unit-cube mesh and
its provenance-bearing external FieldArray. From the repository root:

```sh
cmake --build build --target benchmark_fem_reaction -j2
mkdir -p /tmp/icarion-sc-benchmark
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 \
  build/tests/physics/spacecharge/benchmark_fem_reaction \
  examples/fieldsolver/fem_reaction/fieldsolver.json \
  /tmp/icarion-sc-benchmark/1000.h5 1000 3
```

Repeat with 3000 and 10000 ions and distinct output filenames. Existing HDF5 files
are rejected rather than overwritten. The executable accepts 1–100000 ions and
1–20 repeats, but 100000 must be an intentional, potentially expensive run.
Append `--energy` to measure and persist energy components as well.

The cloud uses seed 42, elementary positive charges and coordinates in
`[0.25,0.75]^3` metres, with a 1 µm x displacement per repeat. It is a **field-update
microbenchmark, not a trajectory simulation**. A non-cube mesh may reject the cloud.
The reference configuration must meet the normal `fem_reaction` provenance and
boundary requirements. SC residual tolerance is 1e-8.

Each JSON line reports packing, spatial lookup, boundary-potential evaluation,
FEM solve, field sampling, direct pairs, total update and actual HDF5 trajectory
append time. Startup and HDF5 creation are reported separately. HDF5 field samples
under `/benchmark_field_samples` are diagnostic comparison data, not the Runtime
SC snapshot feature. Their write time is excluded from trajectory-append timing.
Append measurements include normal OS caching, not a forced durable-disk flush.

For numerical comparisons between builds:

```sh
python3 tools/benchmark_fem_reaction_compare.py reference.h5 candidate.h5
```

This checks matching coupling signatures, positions, times, stages, finite fields
and componentwise tolerances, and reports absolute and relative-L2 field errors.
There is deliberately no hardware-dependent CTest wall-time threshold.

Run the comparison tool's regression tests separately (requires `h5py` and
`numpy`):

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/physics/spacecharge/test_benchmark_fem_reaction_compare.py
```

## Initial measurements (local workstation, September 2026)

Three repeats, median wall times, Release build, AMD Ryzen 9 7950X under WSL,
one OpenMP thread, nice 19. Workstation activity was not isolated or stopped.
These numbers are indicative, not a
dedicated-machine performance certification. Baseline was the direct model before
reduced-system caching, with timing instrumentation added.

| Mesh | Ions | Field update | Direct pairs | Boundary potentials | FEM phase | HDF5 append |
|---|---:|---:|---:|---:|---:|---:|
| 45 nodes / 100 tets | 1,000 | 7.06 ms | 5.68 ms | 0.264 ms | 0.0029 ms | 1.04 ms |
| 45 nodes / 100 tets | 3,000 | 55.31 ms | 51.30 ms | 0.827 ms | 0.0039 ms | 3.05 ms |
| 45 nodes / 100 tets | 10,000 | 580.76 ms | 567.31 ms | 2.734 ms | 0.0048 ms | 9.98 ms |
| 684 nodes / 2,567 tets | 10,000 | 611.55 ms | 558.51 ms | 27.764 ms | 0.1360 ms | 9.36 ms |

The fine mesh used the same unit-cube geometry-builder spec with `mesh.size_m`
changed from 0.5 to 0.125. It has 486 boundary nodes and 198 free DOFs. It is still
much smaller than a realistic high-resolution instrument mesh.

After caching the reduced matrix, free-node mapping and boundary coupling matrix,
the fine-mesh FEM phase measured 0.0842 ms. Total update measured 627.52 ms rather
than 611.55 ms: **no demonstrated overall speedup**, with timing variation dominated
by the unchanged pair loop. All saved field components were bitwise equal for
all four benchmark cases and all three repeats.

Four RK4 stage updates at 10k ions therefore cost roughly 2.3–2.5 s on these
fixtures, before additional refreshes and other simulation work.

A subsequent **single measured update with 100,000 ions** on the coarse mesh,
using the cached implementation, took 56.732 s: 56.591 s pairs, 0.0282 s boundary
potentials, 0.1107 s lookup and 0.0950 s trajectory append (outside update time).
The pair count was 4,999,950,000. No competing build or CTest run was started during
this measurement. It has no repeated-run uncertainty estimate. Four such updates
would cost about 227 s, before additional refreshes and other simulation work;
this multiplication is **not a measured complete RK4 trajectory run**.

## Remaining work

- Replace both O(N²) pair summation and O(N * boundary_nodes) potential summation
  with an explicitly error-controlled scalable method; preserve direct reference.
- Validate mixed-sign charges, cancellation, tight clusters and near-electrode
  clouds, not just aggregate timings or a checksum.
- Add suitable reusable preconditioning/warm starts if large-mesh profiles justify
  them; reduced-system caching alone does not provide these.
- Repeat on a representative instrument mesh and measure end-to-end RK4/RK45,
  rejected steps, trajectories and output cadence.
- Set accuracy and throughput targets before claiming 10k/100k release support.

The original raw artifacts were temporary and are no longer retained. The numbers
above record the observed run, not an archived reproducibility dataset. Regenerate
the benchmark on the target system and retain both JSON output and HDF5 samples
when using results for a release decision.
