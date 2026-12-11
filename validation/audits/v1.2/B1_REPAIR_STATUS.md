# B1 repair status

Local final checkpoint, 2026-10-13: **B1 infrastructure COMPLETE**.
The separately authorized output embedding repair resolves the last mandatory
contract failure. This is readiness for the scoped campaign, not physical
campaign or release acceptance. No physics, numerical algorithm, reference or
scientific threshold changed. Earlier unrelated working-tree changes remain.

## Output embedding follow-up

The writer now enforces ICARION_HDF5_MAX_EMBED_BYTES per external input, with
strict size_t parsing, uint64 limit metadata, explicit per-input statuses and
unchanged independent SHA256 hashing. Default remains unlimited; zero admits
empty files only. The analyzer checks actual payload sizes, source hashes and
status consistency. A small empty reaction database adds no reactions and
provides the positive embedding control beside the oversized species database.

Both rebuilt HDF5 writer CTests passed. The three new C++ cases passed 230
assertions, including exact/above/zero boundaries, invalid settings, maximum
size_t, missing/unreadable inputs and default behavior. All 436 Python tests
passed (93 B1 including 18 embedding regressions; 343 FieldSolver).
Ruff, strict documentation build and git diff --check passed.

Real output E2E evidence:
/tmp/icarion-b1-embedding-e2e-20261013-accepted/results/physics/output_diagnostics/output_diagnostics_gate_summary.json.
Overall PASS: expected=3, executed=3, analyzed=3, failed=0, missing=0.
The bundled species database is skipped at 1024 bytes, the 16-byte empty
reaction database is embedded, and primary/full trajectories agree exactly.
The earlier failing run below is retained as pre-repair evidence, not current status.

Files changed by the output embedding follow-up (relative to the preceding ZIP):

- src/core/io/hdf5Writer.cpp
- tests/io/test_hdf5_writer_v2.cpp
- validation/scripts/physics/validate_output_diagnostics_e2e.py
- validation/scripts/tests/test_output_embedding.py (new)
- docs/HDF5_OUTPUT_STRUCTURE.md
- rtd/output-files.md
- validation/README.md
- validation/PUBLISHING.md
- validation/audits/v1.2/B1_REPAIR_STATUS.md
- validation/audits/v1.2/B1_MIGRATION_REPORT.md
- validation/audits/v1.2/B1_FINAL_SCOPE.md
- validation/audits/v1.2/B1_FINAL_SCOPE.json
- validation/audits/v1.2/inventory_b1.py

## Completed infrastructure

- Current-tree database selection is supported by model-loader tracing and six
  exact bounded old/local comparisons. Legacy EHSS/IPM sample differences are
  recorded, not assumed equivalent. Current strict GRHSS does not consume them.
- 153 active instrument and seven transport representations are schema-valid
  run copies. Six instrument and seven transport bounded comparisons are exact.
- Inventory: 842 rows, including 335 concrete generated configurations.
  303 generated schemas pass; all 295 simulation configurations pass dry-run.
  Eight TWIMS phase-solve configs use a different interface and were not dry-run.
  32 incompatible generated performance/SC configs remain explicitly rejected.
- IPM, TWIMS, multi-event and output default inventories are materialized.
  Required counts and separate workflow/physical conclusions are recorded.
- Mandatory manifest failures stop execution. Selected executables/configs are
  identified, process failures/logs retained, missing/empty/partial analysis
  cannot become a successful complete case set. Standalone analyzer output
  directories and explicit TWIMS paths are guarded.
- All 549 protected historical config/result/figure/log entries match the
  original audit SHA256 snapshot. No historical migration overwrites occurred.

See [migration evidence](B1_MIGRATION_REPORT.md),
[scope and commands](B1_FINAL_SCOPE.md) and
[machine-readable scope](B1_FINAL_SCOPE.json).

## Verification actually executed

- 418 Python tests passed in 40.52 s: 75 B1 and 343 FieldSolver tests, including
  existing acceptance infrastructure. Two expected sparse synthetic
  thermalization NumPy warnings; no physical PASS inferred from these fixtures.
- Eleven existing-build CTests passed: GasFlowTransport,
  InteractionPotentialCollisionHandler, MultiGasCollision, MultiGasReaction,
  InstrumentBasic, IMSDrift, TOFFlightTime, LQITStability, OrbitrapFrequency,
  FTICRCyclotron and QuadrupoleFilter. No fresh C++ build was claimed.
- Schema/dry-run inventory above; 38 bounded simulations / 19 equal pairs,
  retained with config and array identities in B1_RUNTIME_COMPARISONS.json.
- Real default IPM end-to-end passed all four existing gates, including its
  selected-build CTest, sample precompute and runtime. Evidence:
  /tmp/icarion-b1-final-ipm-e2e/results/physics/ipm/ipm_gate_summary.json.
- Real default output diagnostics **FAIL**. Evidence:
  /tmp/icarion-b1-final-output-e2e-2/results/physics/output_diagnostics/output_diagnostics_gate_summary.json.
  Expected/attempted/executed/readable = 3/3/3/3; successful analysis = 2,
  failed = 1, missing = 0. Both primary/full comparisons pass; embed_cap fails.
- Relevant Ruff passed: complete FieldSolver command plus all changed/new
  validation script Python files and inventory_b1.py. An additional recursive
  legacy-directory check found 35 existing import/unused-import errors in
  untouched files; unchanged audits/diagnose.py also has one import-order error.
  They were not suppressed or expanded into unrelated edits.
- Python AST syntax checked for 49 changed/untracked validation Python files;
  bash syntax checked for eight changed shell scripts.
- Strict MkDocs build passed, site at /tmp/icarion-b1-final-docs-20261013.
- git diff --check passed.

No full physics/instrument/Elmer/release/performance campaign was run, as
requested. No physical validation status is promoted by schema, dry-run,
synthetic tests or bounded equivalence probes.

## Previous blocker (resolved by the output embedding follow-up)

Before the follow-up, source had no ICARION_HDF5_MAX_EMBED_BYTES handling or embed_max_bytes
metadata required by the mandatory analyzer. The authorized production IO
repair and stronger byte-level checks now pass that same three-case workflow.
No mandatory case was removed and no scientific criterion was relaxed.

Independent quantitative reaction/thermalization acceptance, diffusion
uncertainty and analytical SC references remain scientific future work, not
newly invented acceptance gates. Incompatible legacy geometries remain intact.

## Files changed in this final repair round

Existing files:
- validation/README.md
- validation/PUBLISHING.md
- validation/audits/v1.2/B1_REPAIR_STATUS.md
- validation/audits/v1.2/B1_MIGRATION_REPORT.md
- validation/audits/v1.2/B1_CONFIGURATION_INVENTORY.csv
- validation/audits/v1.2/inventory_b1.py
- validation/scripts/run_physics_suite.sh
- validation/scripts/run_instrument_suite.sh
- validation/scripts/run_instrument_tests.sh
- validation/scripts/thermalization/generate_thermalization_configs.py
- validation/scripts/thermalization/test_single_config.sh
- validation/scripts/thermalization/analyze_thermalization_complete.py
- validation/scripts/instrumentation/fticr/analyze_fticr_frequencies.py
- validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequency.py
- validation/scripts/instrumentation/quadrupole/analyze_quad_stability.py
- validation/scripts/physics/validate_combined_drift.py
- validation/scripts/physics/validate_diffusion_einstein.py
- validation/scripts/physics/validate_ipm.py
- validation/scripts/physics/validate_multi_event_mode.py
- validation/scripts/physics/validate_ou_comparison.py
- validation/scripts/physics/validate_output_diagnostics_e2e.py
- validation/scripts/physics/validate_tims_elution.py
- validation/scripts/physics/validate_twims_fieldsolver_example.py

New files:
- validation/audits/v1.2/B1_DATABASE_IDENTITY.json
- validation/audits/v1.2/B1_RUNTIME_COMPARISONS.json
- validation/audits/v1.2/B1_FINAL_SCOPE.json
- validation/audits/v1.2/B1_FINAL_SCOPE.md
- validation/scripts/instrumentation/prepare_config.py
- validation/scripts/thermalization/database_identity.py
- validation/scripts/physics/execution_evidence.py
- validation/scripts/tests/test_b1_final.py

No pushes, commits, branches, tags, releases, pull requests, merges or remote
Git operations were performed. All changes remain local.
