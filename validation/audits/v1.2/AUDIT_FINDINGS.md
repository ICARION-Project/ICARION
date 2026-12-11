# Validation bench findings

Audit date: 2026-10-10. Repository: `/home/chsch95/ICARION-v1.2-sync`.
Source HEAD: `f53a824c27cc61cdf932884180847b048c886ab2`, with existing local repairs.
Locations refer to this working tree, not the historical commits. No fixes were made.

Priority meanings: P0 blocks a defensible release verdict; P1 should be resolved
before the affected release step; P2 improves coverage or reporting; P3 is future
science outside the present release scope. A broken benchmark does not by itself
demonstrate a broken production model.

## F01 — P0: test-log acceptance can report a failed suite as PASS

- Location: `validation/scripts/fieldsolver/run_p2_b_evidence.py:1815`, calls at 1940 and 1946.
- Observation: `test_result_row` checks only whether a string occurs. The Python
  marker is `passed in`. A synthetic log containing `1 failed, 251 passed in
  34.03s` produces PASS. Reproduction and result are in `diagnose.py` and
  `diagnostics/log_marker_probe.json`; no real log was changed.
- Consequence: the standalone release aggregator cannot establish that its
  prerequisite suites passed. A stale successful CTest substring is similarly
  insufficient. The CI step's process failure handling offers a separate guard,
  but does not repair this input contract for local use.
- Recommendation: consume structured suite results and recorded exit codes,
  require nonzero expected test counts and zero failures, and bind them to the
  same build/run. Add negative controls for mixed pass/fail and stale logs.
- Blocks release: yes, until the authoritative acceptance path is fail-closed.

## F02 — P0: mandatory physical evidence is checked for presence, not uniformly for PASS

- Locations: `run_p2_b_evidence.py:135`, `:1853`, `:1958` (same directory as F01).
- Observation: the classifier requires PASS for `FUNCTIONAL_CASES` and PV-10,
  but otherwise examines only rows explicitly labeled FAIL. The provenance gate
  checks that `PHYSICAL_EXPECTED` names occur. The final condition rejects FAIL,
  not arbitrary non-PASS states. An isolated classifier probe with
  `PV-02.rot_fd = NOT_RUN` still returns `P2_FULL_PHYSICS_PROMOTION_CANDIDATE`.
  See `diagnostics/classifier_status_probe.json`. This is a helper-level probe,
  not a claim that a full forged campaign was executed successfully.
- Consequence: malformed, partial or differently versioned summaries can evade
  the intended mandatory-case status check. `by_case` also collapses duplicates
  without rejecting them. Normal runner output is more constrained than these
  externally supplied inputs.
- Recommendation: validate a versioned evidence schema; require exactly one
  finite, threshold-checked PASS for every mandatory case, separately enumerate
  permitted diagnostics, and reject unknown statuses and conflicting duplicates.
  Make P1 compatibility requirements explicit rather than optional aggregator input.
- Blocks release: yes for the claim that the marker guarantees complete evidence.

## F03 — P0: current hashes are recorded without binding all imported evidence to that build

- Locations: `run_p2_b_evidence.py:1826`, `:1842`, `:1865`, `:1979`;
  `run_fieldsolver_physical_validation.py:3433`.
- Observation: the aggregator checks nonempty embedded FieldArray Git hashes
  against the current HEAD prefix and a currently clean tree. It hashes current
  executables and summaries, but does not compare every imported case's recorded
  executable/script/threshold hashes against the current build. Input test logs
  have no enforced source identity. The physical runner manifest records HEAD,
  binary hashes and dependency information, but not a complete dirty-source identity.
- Consequence: a different embedded commit is normally rejected; stale evidence
  from a dirty build at the same HEAD, or old unbound logs, is not reliably rejected.
  Hashing a file now establishes its present identity, not which binary produced it.
  Provenance scanning also skips unreadable HDF5 files rather than counting each
  missing mandatory artifact as a provenance failure.
- Recommendation: require immutable per-run source/build identity, clean-state or
  full source digest, binary hashes at production time, all required artifact hashes,
  and matching identities across every prerequisite. Reject missing/corrupt artifacts.
- Blocks release: yes unless equivalent complete binding is explicitly audited
  outside the current aggregator; preferably fix the gate before the campaign.

## F04 — P1: static-FEM supplement is disconnected from release automation

- Locations: `validation/scripts/fieldsolver/run_fem_release_supplement.py:2`,
  `:40`; `.github/workflows/release-packages.yml:623`, `:649`.
- Observation: the supplement calls spherical, matching-mesh Elmer and separate-mesh
  Elmer campaigns. No workflow calls this script, and the P2-B aggregator has no
  supplement input. Its own docstring calls these checks mandatory; the older
  `tests/physics/fieldsolver/ELMER_COMPARISON.md:3` calls that campaign optional.
- Consequence: the release marker can be emitted without this additional evidence.
  A valid historical supplement exists for `1661e979`, not the current repairs.
- Recommendation: settle the release policy, make the agreed supplement an explicit
  gate and retained artifact, and require its source/binary identity to match P2-B.
- Blocks release: yes under the stated final FEM acceptance scope; independent
  manual acceptance is possible only if explicitly required and documented.

## F05 — P1: release physical job does not declare all test dependencies

- Location: `.github/workflows/release-packages.yml:594`–`:619`.
- Observation: this job installs NumPy, h5py, Gmsh, jsonschema and
  `requirements-fieldsolver-validation.txt` (meshio/scikit-fem/SciPy). It then runs
  pytest and the full CTest set, including the Matplotlib-based Einzel test.
  Neither pytest nor Matplotlib is explicitly installed in that job. The normal
  FieldSolver workflow now declares both.
- Consequence: success depends on the hosted image's incidental Python packages.
  This was found by static dependency tracing, not by executing hosted CI.
- Recommendation: declare all dependencies in the release job/environment and
  verify it in a clean environment.
- Blocks release: should be corrected before relying on hosted release tests.

## F06 — P1: legacy benchmark configs violate the public v1.2 schema

- Locations: representative `validation/configs/instruments/ims/ims_ehss_10Td_10Pa.json:9`, `:17`
  (see exact JSON property paths in `diagnostics/schema_results.json`);
  `validation/scripts/performance/generate_performance_configs.py:65`;
  `validation/scripts/instrumentation/configs/generate_spacecharge_configs.py:110`.
- Observation: 507 JSONs were inspected; 497 contain a simulation section and
  all 497 fail the current schema. The other ten are not simulation configs and
  must not be counted as 10 additional broken simulations. Violations include
  `num_threads`, `domain_index`, `species_database_path`, gas-species arrays,
  `uniform_field_V_m`, and the identifier `None`. Generators still emit several
  obsolete forms. This includes 72 files in `quadrupole_old_partial`.
- Counter-evidence: three representative runtime `--dry-run` calls all return
  zero. Thus schema failure is not proof of runtime rejection; the parser accepts
  compatibility forms which the schema disallows. Those dry runs do not establish
  that each legacy field key still produces its intended physics.
- Recommendation: resolve generator/schema/runtime contracts before using these
  configs as current release evidence; explicitly test effective physical values.
  Do not just suppress schema errors or bulk relabel historical evidence.
- Blocks release: affected non-FieldSolver campaigns require review first.

## F07 — P1: simulation-suite success is often not a physical verdict

- Locations: `validation/scripts/physics/validate_reaction_kinetics.py:385`–`:415`;
  `validation/scripts/run_physics_suite.sh:562`; `run_instrument_suite.sh:346`;
  `validation/scripts/thermalization/run_thermalization_tests.sh:96`.
- Observation: reactions, legacy SC and instrument suite runners chiefly combine
  process exit codes; reaction runner explicitly directs users to a later analyzer.
  Thermalization summary temperature-error cells remain `TBD`. Analysis is a
  separate runner, not guaranteed by suite completion. Instrument missing-config
  skips are permitted, including an all-skipped successful exit (`:428`).
- Consequence: completion cannot justify README labels such as physics Complete.
- Recommendation: separate execution status from scientific acceptance, require
  expected case counts and analysis artifacts, and aggregate quantitative verdicts.
- Blocks release: yes if these runner exit codes are used as physical acceptance.

## F08 — P1: diffusion comparison has no numerical acceptance gate

- Locations: `validation/scripts/physics/validate_diffusion_einstein.py:97`,
  `:206`, `:344`–`:353`, `:374`; `validation/README.md` final Notes section.
- Observation: an implemented MSD/Einstein comparison exists, contradicting the
  README. A computed ratio and fit R² are reported with status `ok` regardless
  of their values. The D reference uses a database mobility rather than an
  independently measured low-field mobility from the same collision model.
  Default: 400 ions, one seed (42), 2.8 ms, 10 ns timestep, no confidence interval.
- Consequence: zero diffusion can be reported as successful analysis (constant
  MSD gives slope zero and the special R² branch gives 1). This is a diagnostic
  comparison, not a validated diffusion coefficient or a closed Einstein test.
- Recommendation: require finite nonzero observables, equivalent model/gas K,
  independent mobility measurement, fit-window/finite-time checks and statistical
  uncertainty; agree physical tolerances before promoting this to a gate.
- Blocks release: blocks a diffusion-validation claim, not a scoped static-FEM release.

## F09 — P1: legacy Coulomb-expansion reference is not an applicable analytical law

- Locations: `validation/scripts/physics/analyze_spacecharge.py:5`, `:45`, `:68`;
  `validation/scripts/instrumentation/configs/generate_spacecharge_configs.py:142`.
- Observation: the analyzer fits cloud width to an assumed square-root time law
  and averages all stored positions without an alive-ion mask. For a cold finite
  cloud in collisionless free space, finite initial acceleration gives quadratic
  initial displacement; asymptotically finite conversion of electrostatic energy
  gives ballistic expansion. A universal square-root law does not follow.
- Consequence: a good empirical fit is not analytical Coulomb validation and can
  mix boundary truncation into cloud statistics. Direct/grid cases also need
  equivalent boundary conditions; a grounded finite Poisson box is not free space.
- Recommendation: quarantine this physical claim and use the existing isolated-pair
  invariant and controlled image-charge/FEM tests for the scoped release; later
  add a derived uniform-sphere expansion reference and loss-aware analysis.
- Blocks release: only if this legacy fit is retained as SC physical acceptance.

## F10 — P1: mixture mobility drops failed cases before deciding success

- Location: `validation/scripts/physics/validate_gas_mixture_mobility.py:434`,
  `:442`, `:479`, `:506`.
- Observation: failed simulations/analysis are skipped, while success compares
  passed results with the length of the remaining list, not five requested mixtures.
- Consequence: a surviving subset can pass with missing cases; 0/0 is also printed
  as success before plotting, although plotting may then fail incidentally.
- Recommendation: preserve failed rows, require all five cases, and gate on
  explicit finite metrics. Add missing-case negative controls.
- Blocks release: must fix before using this suite for mixture acceptance.

## F11 — P2: named instrument tests overstate trajectory coverage

- Locations: `tests/instruments/test_fticr_cyclotron.cpp:137`;
  `tests/instruments/test_quadrupole_filter.cpp:129`, `:203`;
  `tests/instruments/test_ims_drift.cpp:368`, `:489`.
- Observation: FTICR and quadrupole named tests primarily assert local analytical
  formula helpers, not measured production trajectory frequencies/transmission.
  Several IMS mobility tests are hidden `[.]` and `[!mayfail]`. Several HSS/OU
  thermalization fixtures also use `[!mayfail]`.
- Consequence: all CTests passing does not imply those physical comparisons passed.
  Boris trajectory tests and external instrument analyzers provide different,
  narrower evidence and should be reported separately.
- Recommendation: publish actual test scope and expected-failure inventory; add
  enforced production-observable tests where release claims require them.
- Blocks release: not automatically; blocks unsupported instrument-wide claims.

## F12 — P2: empirical stochastic tolerances and uncertainty are incompletely documented

- Locations: `validation/scripts/thermalization/analyze_thermalization_complete.py:375`;
  `validation/scripts/physics/validate_gas_mixture_mobility.py:449`;
  `tests/physics/reactions/test_stochastic_reaction_handler.cpp:919`;
  `tests/physics/spacecharge/test_poisson_solver.cpp:162`, `:258`, `:278`.
- Observation: temperature quality bands, 10% mobility bands, fixed branching
  windows and 30–45% grid-potential bounds are engineering checks, not generally
  derived confidence limits. Many ensembles use a single seed. The broad Poisson
  checks can reject zero but cannot certify precision; manufactured refinement
  and pair/image tests supply stronger complementary evidence.
- Recommendation: report each bound's basis and separate sampling, finite-domain,
  discretization and model error. Add multi-seed/particle-count convergence later.
- Blocks release: no, if scope and uncertainty are honestly limited.

## F13 — P2: historical evidence and publishing paths are not a complete portable archive

- Locations: `validation/published/v1.0.0/physics/README.md:3`;
  `validation/scripts/export_run_bundle.sh:92`; `validation/PUBLISHING.md:32`;
  `validation/VALIDATION_REPORT_v1.0.0.md:5`.
- Observation: the published physics bundle is a placeholder. Retained logs and
  figures do not consistently carry source/build/seed identities. The exporter
  correctly preserves suite manifests, logs, figures and JSONs under `results`,
  but does not generically export FieldSolver root summaries, per-case meshes,
  policy files or an analysis dependency lock. FieldSolver historical outputs are
  primarily under ignored `build/`, not the absent `validation/results/` or `runs/`.
- Recommendation: export an explicit evidence manifest with configs, references,
  thresholds, script hashes and artifact checksums; retain large data externally
  with resolvable checksums. Keep historical dates and versions visible.
- Blocks release: portable release evidence must be assembled; old reports are not
  invalidated simply because their underlying datasets are not in Git.

## F14 — P2: runners have inconsistent binary discovery and output safety

- Locations: `validation/scripts/run_physics_suite.sh:263`–`:284`, `:328`, `:445`;
  `validation/scripts/thermalization/test_single_config.sh:19`, `:46`;
  `validation/scripts/physics/validate_space_charge_adaptive_parity.py:29`;
  `validation/scripts/performance/run_performance_suite.sh:9`, `:402`.
- Observation: the physics preflight breaks immediately after setting NEED_ICARION,
  making its IPM precompute flag unreachable. `--icarion-bin` is not forwarded to
  all subrunners. Some tools hardcode `build/src`; the adaptive SC script ignores
  isolated suite output and uses legacy result/log paths. Performance can return
  success after zero matched benchmarks. Several scripts create output at import.
- Recommendation: centralize discovery and require fresh run directories, complete
  expected counts, timeout policies and retained subprocess logs. Until repaired,
  do not run the all-suite umbrella against historical output locations.
- Blocks release: affected commands need preflight or a reviewed isolated alternative.

## F15 — P3: no broad experimental or large-N certification

- Locations: `tests/physics/spacecharge/FEM_SC_SCALING.md:3`, `:48`;
  `examples/fieldsolver/einzel_lens/README.md` numerical limitations.
- Observation: 1k–10k short SC runs and field-update measurements are workload-
  specific, with direct pairs remaining quadratic. Database mobility comparisons
  are not traceable experimental instrument datasets. No reviewed end-to-end
  experimental dataset establishes arbitrary-device accuracy or practical 100k SC.
- Recommendation: keep experimental FEM reaction coupling scoped; schedule
  scalable SC algorithms and device-specific measurements separately.
- Blocks release: no, unless such broader capabilities are advertised as validated.
