# FieldSolver release acceptance contract

This contract repairs acceptance infrastructure. It is not evidence that the
current working tree has passed physical release validation.

## Entry point and evidence format

Run `validation/scripts/fieldsolver/run_release_acceptance.py` only for the
separate final campaign. It requires a **new** directory below `validation/runs/`,
builds CPU executables from scratch, and does not import historical campaigns.
For example, on a separately approved clean local checkout:

```bash
python3 validation/scripts/fieldsolver/run_release_acceptance.py \
  --output-dir validation/runs/approved-rc-unique-name \
  --elmergrid /configured/path/ElmerGrid \
  --elmersolver /configured/path/ElmerSolver \
  --elmer-modules /configured/path/modules
```

Elmer paths may instead be provided through `ELMERGRID` and `ELMERSOLVER`.
Modules are optional when Elmer resolves its installed modules itself. CI uses
repository variables `ELMERGRID`, `ELMERSOLVER`, and `ELMER_MODULES`. Elmer must
be provisioned on the release runner; absence fails the run, never skips it.
`FIELDSOLVER_RELEASE_RUNNER` can select a provisioned Ubuntu runner label;
the default `ubuntu-latest` fails if no Elmer installation is available. The
six-hour job timeout is a safety limit, not a measured campaign runtime.
The supplement is not added to normal pull-request CI. Dependencies include
pytest, Matplotlib, NumPy, SciPy, h5py, Gmsh, jsonschema, meshio, and scikit-fem.

`--diagnostic` permits a stable dirty source tree but can never emit
`ICARION_FIELDSOLVER_V1_2_RELEASE_PASS`. The final clean commit must be prepared
separately after review. The runner does not commit or contact Git remotes.

The former P2-B CLI accepting arbitrary campaign roots and text logs has been
replaced by `run_p2_b_evidence.py --validation-run RUN`. That command produces
only an intermediate `P2_B_CLOSURE_PASS/FAIL`, not a release decision. Historical
JSON and logs remain readable for diagnosis; they are not valid format-1 run
receipts. The existing `classify()` function is diagnostic, not a release gate.

## Mandatory evidence

Format version 1 requires build, CTest, pytest, P1 compatibility, P2 physical,
FEM supplement, and P2 closure stages from the same run. CTest must execute its
entire fresh-build discovery inventory, including FieldSolverContracts and
FieldSolverEinzelLensExample. Both test suites require a zero process exit code,
nonzero executed count, valid JUnit, consistent counts, and no failures, errors,
or skips. Console logs are retained but never parsed for PASS.

`validation/fieldsolver/release_evidence_inventory.json` fixes the existing
case names, metric names, reported limits, and supporting artifact roles:

- P1 compatibility: all 17 PV-01/PV-05/PV-07 rows, including signed Neumann
  solves, basis solves, and runtime composition.
- P2: 60 mandatory rows and 5 diagnostic rows, including all
  RELEASE_EXPECTED_SUBCASES, PHYSICAL_EXPECTED, and four PV-10 trajectories.
- Closure: 28 mandatory rows and 11 diagnostic rows, including every FUNCTIONAL_CASES entry,
  finest quadrupole trajectory accuracy, and refinement acceptance.
- Supplement: spherical capacitor (8 checks), matching-mesh Elmer (88 checks),
  and separate-mesh Elmer (58 checks), with complete policy-defined levels.

Rows labelled diagnostic in the inventory may be absent; when present they
must remain `DIAG`, contain finite required metrics, and have bound artifacts.
They cannot replace mandatory PASS rows. This preserves coarse trajectory,
Ez review, default-tolerance, and other previously informational results.

The inventory describes the existing result contract; it is not a new physical
reference dataset. Its reported limits reproduce the existing runner outputs.
PV policy limits/comparators are additionally checked against the existing
physical policy. Runner-local closure/PV-08 gates retain their original rules.
One pre-existing reporting discrepancy is handled explicitly: quadrupole
refinement reports a zero limit but its implementation allows an increase up
to 1e-15. Acceptance preserves that implementation tolerance. No scientific
threshold or reference solution is changed. Supplement numerical checks are
re-evaluated from levels against the existing sphere and Elmer policies.

## Source, build and artifacts

The runner captures source identity before building: HEAD, dirty status, and a
content/mode inventory of tracked and nonignored untracked source files. This
includes scripts, policies and configuration inputs. After a fresh build it
records executable/library hashes, including CTest binaries, and a unique run
identifier. Every subsequent stage records this identity before and after its
process, the actual exit code, and hashes of its generated files (including
configs, reports, fields, meshes and trajectories).

Final verification compares every stage identity, current source and binaries,
and every recorded artifact. Missing, added, unreadable or changed artifacts
fail acceptance. HDF5 datasets are read, including compressed chunks; corrupt
files are not skipped. Supplement PASS, source, executable, campaign statuses,
complete check inventory and numerical gates are independently required.

The first failed stage stops the sequence. Partial directories/logs and failure
receipts remain available; CI uploads them with `always()`. Publication depends
on the physical-validation job succeeding. Existing output directories are
never overwritten. A clean matching HEAD alone is insufficient.

These local hashes detect mixing, staleness and accidental edits; they are not
cryptographic signatures against an attacker able to replace the runner and all
receipts. Synthetic tests exercise successful and adversarial acceptance without
launching FEM campaigns. Actual run time, external dependency provisioning and
end-to-end physical results still require the separate approved release run.
