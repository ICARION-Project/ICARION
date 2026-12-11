# Validation script interfaces

Run commands below from the repository root in a complete source checkout. This
page owns execution interfaces; [the validation overview](../README.md) owns physical
questions, references and interpretation. Scripts do not share one universal CLI,
working directory or result layout. Inspect their source and help where supported.

## Suite entry points

| Entry point | Inputs and options | Result and limits |
| --- | --- | --- |
| `run_physics_suite.sh` | `--icarion-bin`, `--python`, `--run-dir`/`--run-id`, `--config-jobs`, `--thermalization-mode`, explicit targets; `--list`, `--dry-run`, `--help`. | Runs selected physics drivers. Default selects all; manifests/receipts/counts distinguish execution, analysis, physical verdict and rejection. |
| `run_physics_analysis.sh` | `--results-root`, explicit component-directory overrides, `--python`, analysis names, `--list`/`--help`. | Analyzes existing outputs; it does not rerun missing simulations. Environment run root influences discovery. |
| `run_instrument_suite.sh` | `--binary`, `--config-root`, `--run-dir`, jobs/threads, explicit instruments, `--list`/`--help`. | IMS, FT-ICR, LQIT, Orbitrap, TOF and quadrupole runners. Supplied/generated compatible configurations are required. |
| `run_instrument_analysis.sh` | `--help` describes data-directory/root and configuration overrides. | Dispatches specific analyzers; the singular Orbitrap frequency analyzer is selected. Some standalone helpers are legacy. |
| `run_all_suites.sh` | Run-root and suite parallelism options. | Runs broad physics, instrument and performance workflows; it is not a bounded smoke command. |
| `performance/run_performance_suite.sh` and `run_performance_analysis.sh` | `--help`, categories/run-root controls. | CPU timing workflows and reports. GPU categories retained in this runner are skipped; this is not GPU qualification. |
| `thermalization/run_thermalization_tests.sh` | Positional `quick`, `subset` or `full`; `ICARION_VALIDATION_RUN_DIR`, `ICARION_BIN`, `THERM_JOBS`. | Reads matching generated configurations. It has no `--help` mode and creates a results directory before rejecting an unknown mode. Full coverage differs from quick/subset coverage. |

Discover without running simulations:

```bash
bash validation/scripts/run_physics_suite.sh --help
bash validation/scripts/run_instrument_analysis.sh --help
python3 validation/scripts/fieldsolver/run_fieldsolver_v12_campaign.py --help
```

The physics runner lists thermalization, gas flow, combined drift, gas-mixture
mobility, mixture thermalization, spacecharge, reactions, IPM, TIMS, TWIMS,
multi-event, output diagnostics, diffusion and OU comparison targets. Aliases and
exact normalized keys are defined in the script. Analysis has a smaller target list.
No fixed runtime bound applies to the whole collection.

## Focused physics interfaces

Paths in this section are relative to `validation/scripts/`.

| Script or family | Interface and dependencies | Output/interpretation |
| --- | --- | --- |
| `thermalization/generate_thermalization_configs.py`, `analyze_thermalization_complete.py` | Generator creates source-tree configurations. Analyzer supports single-file analysis, `--case-report CONFIG REPORT`, `--batch RESULTS --output-dir NEW_DIR`, and `--figures RESULTS --output-dir NEW_DIR`. NumPy/SciPy/h5py/Matplotlib. | Moments, speed-distribution diagnostics and figures; optional unavailable fits are not physical passes. |
| `physics/validate_gas_flow_transport.py`, `validate_combined_drift.py`, `validate_mixture_thermalization.py`, `validate_ou_comparison.py` | Existing generated-case drivers; select binary via `ICARION_BIN` and isolate outputs with the run-root environment. These are not all argparse `--help` interfaces. | Logs, configurations, HDF5, numerical summaries and plots or explicit negative-case records. |
| `physics/validate_gas_mixture_mobility.py` | Inspect its parser and suite-selected arguments for binary/output control. | Per-mixture velocity/reference/error rows; missing mixture coverage rejects the checked result. |
| `physics/validate_reaction_kinetics.py` | `--icarion-bin`, `--output-root`, `--log-dir`, `--dry-run`, scenario names. Reaction/species inputs and scenario JSON are required. | Scenario outputs and separate execution/diagnostic-analysis statuses. `analyze_reactions.py` and `plot_reaction_validation.py` provide summaries/plots. |
| `physics/validate_ipm.py` | `--help` lists binary, precompute/test and skip controls. Requires a built IPM precompute tool and generated mini sample artifact. | `ipm_gate_summary.json`/Markdown, sample validation, trajectories and logs. A skipped gate is not complete coverage. |
| `physics/validate_multi_event_mode.py` | `--icarion-bin`, species/gas/conditions, ion count, dt/duration, event cap and convergence ladder options. Explicit scoped-reference/bridge options are separate from legacy mode. | Collision diagnostics, detector timing/brackets and convergence rows. Preserve the selected original/default criteria. |
| `physics/scoped_collision_report.py` | `--manifest`, `--manifest-sha256`, `--target-source-digest`, optional `--bridge`/`--bridge-sha256`, new `--output`. | Rechecks bound historical references and reviewed proof artifacts. No source bridge means no transferred target-source claim; energy equivalence remains unestablished. |
| `physics/validate_tims_elution.py` | Generated built-in case; environment binary/run root. | Three-species order and positive-death timing proxy; separate recorded/zero/no-death counts. Wall loss is not distinguished from detector elution. |
| `physics/validate_twims_fieldsolver_example.py` | `--help`/source define main, fieldsolver, generator, ring/phase, output and fixture options. Requires Full, generated maps and geometry dependencies. | Finite-ring preprocessing/composition/runtime evidence, not quantitative convergence. |
| `physics/validate_output_diagnostics_e2e.py` | Built main, generated small/oversized field artifacts and output cases. | Full/minimal/deep diagnostic and embedding-contract checks; not a new physical benchmark. |
| `physics/validate_diffusion_einstein.py` | Argparse binary/species/model/gas/duration/fit-window controls. | MSD fit, diffusion coefficient in m²/s, Einstein ratio, R², CSV/plots/report. Diagnostic; no newly established physical pass criterion. |
| `physics/validate_space_charge_adaptive_parity.py`, `bench_space_charge_adaptive.py`, `analyze_spacecharge.py` | Explicit SC model/configuration and compatible artifacts. | Numerical parity/performance or empirical cloud diagnostics; not quantitative Direct transport certification. |

Do not invoke a driver with `--help` unless it actually supports that option.
Generator/driver startup can write files. Use fresh external output directories
and inspect generated effective inputs before a scientific run.

## FieldSolver and external references

`fieldsolver/run_fieldsolver_v12_smoke.py` and `run_fieldsolver_v12_campaign.py`
accept an explicit `--fieldsolver`. The campaign has `--preset smoke|full`, output
and optional scaling controls. Shared threshold policy owns PASS/FAIL/DIAG rows;
failed gated rows produce nonzero exit. Diagnostic refinement rows do not become
independent physical acceptance. A smoke subset is not the full physical campaign.

A physical-workflow template is:

```bash
python3 validation/scripts/fieldsolver/run_fieldsolver_physical_validation.py --preset smoke --fieldsolver build/src/fieldsolver --icarion-main build/src/icarion_main --builder tools/fieldsolver_geometry_build.py --output-dir /tmp/icarion-field-physical-check
```

This performs solves and simulations. Inputs include generated or imported meshes,
public field configurations and the selected reference-solver dependencies. It writes
`summary.csv`, `summary.json`, `physical_validation_manifest.json`, `report.md` and
case metrics/artifacts. The release preset and element-order/case selections have
different scope. Do not disable the independent reference or substitute a smoke
summary for complete P1/P2 coverage.

Other implemented entries are `run_geometry_build_smoke.py`,
`run_geometry_fieldsolver_e2e.py`, `run_p2_fem_study.py`, `run_p2_cpp_validation.py`,
`run_spherical_capacitor.py`, `run_elmer_comparison.py`, `run_fem_release_supplement.py`
and `run_p2_b_evidence.py`. Inspect each parser: some require existing campaigns,
external Elmer executables/modules or hash-bound artifacts. Spherical/P2/Elmer
supplements can be expensive. Their existence is not a completed comparison.
The [FieldSolver pages](../../rtd/fieldsolver.md) describe model scope.

`fieldsolver/run_release_acceptance.py` is an expensive, source-bound orchestrator,
not an ordinary example command. `release_acceptance.py`, `test_suite_evidence.py`,
`ctest_control.py` and the scientific-claim evaluator verify different parts of its
receipts. Keep actual source/binary/input identity, complete case coverage, process
status and consistent JUnit testcase nodes. Console totals alone are insufficient.
Use fresh CTest control/log ownership rather than overwriting historical evidence.

## Reading HDF5 and retaining results

`common/hdf5_utils.py` delegates species history to `analysis/trajectory.py`.
Supported numeric histories require their own complete species pool; historical
strings remain explicit labels. The shared lifecycle helper counts death at zero.
Older validators can retain specialized selectors, so inspect their assumptions.
The plural Orbitrap helper selects decoded names and reads masses by name. Its
standalone entry retains the legacy relative data/output layout and mean-trajectory
FFT. The suite-selected singular analyzer remains a separate processing entry.

Completion success, per-ion time/death/termination records and observable definitions
must accompany process receipts. A detector interpolation bracket is not exact
contact time. Counts over stored labels, geometric occupancy, active populations
and recorded loss use different cohorts. Validate the intended convention before
combining outputs from different analyzers.

Archive inputs, hashes, raw HDF5, process logs, metric tables and figures in a fresh
run tree. Keep old results with their original identities. Installed runtime packages
do not contain the complete validation tree or external scientific references;
use a full checkout and separately obtained artifacts for these workflows.
