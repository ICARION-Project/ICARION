# Audit summary

2026-10-10 · local `ICARION-v1.2-sync` · HEAD `f53a824c` plus existing repairs.

## 1. What is convincingly validated?

For limited stated fixtures, analytical RK4/RK45/Boris motion, direct Coulomb
pair forces/trajectory invariants and charge-deposition contracts have useful
current test evidence. Eight selected CTests passed during this audit. The
FieldSolver has strong historical analytical and independent numerical evidence:
plates, coaxial and spherical capacitors, signed Neumann/floating conditions,
mesh refinement, scikit-fem and Elmer comparisons. Historical clean-source
P2-B and FEM-supplement acceptance exists for `1661e979`; it is not acceptance
of the present repaired candidate.

## 2. What is only regression-tested?

Many configuration, HDF5, backend-parity, waveform and output contracts are
regressions. Several instrument tests check formulas or expected trends rather
than measured production trajectories. IPM and TWIMS examples primarily check
workflow execution. The Einzel tutorial adds a real end-to-end regression,
ballistic analytical reference and numerical refinement, not experimental lens
validation. Its integration test passed here in 2.56 s.

## 3. What is not currently validated?

The full repaired release candidate has not passed a fresh complete campaign.
Diffusion is implemented as a comparison but lacks quantitative acceptance and
independent same-model mobility. General reaction-network accuracy, arbitrary
instrument accuracy, broad experimental transport agreement and practical
100k-ion SC are not established. Experimental FEM reaction coupling remains
restricted to its documented P1/vacuum/fixed-Dirichlet scope.

## 4. Which workflows have defects?

- P2-B accepts a synthetic failed pytest log because it contains `passed in`.
- Required physical-case presence is not uniformly equivalent to required PASS;
  evidence is not fully bound to the source/build that produced it.
- The release workflow omits the spherical/Elmer supplement and does not declare
  pytest/Matplotlib in its physical-test job.
- All 497 stored simulation configs inspected fail the strict current schema.
  Three sampled runtime dry runs nevertheless accept legacy compatibility forms.
  This discrepancy is not proof that all simulations crash or produce wrong data.
- Several legacy suite success codes cover execution, not physical analysis;
  mixture mobility can drop failed cases, and instrument suites permit skips.
- The legacy SC square-root expansion fit is not an applicable universal Coulomb
  reference. Performance/legacy helper paths and provenance export need preflight.

## 5. What must be regenerated?

On the final reviewed source and build: full CTests/Python tests, P1 compatibility,
complete P2 PV-01…PV-10, P2-B closure, sphere and both Elmer mesh studies, required
installed/package checks, and the explicitly selected non-FieldSolver physical
comparisons. Historical v1.0/v1.1 and earlier v1.2 results must retain their dates
and identities. No historical result was overwritten during this audit.

## 6. What must be fixed first?

First make acceptance fail-closed and source-bound (F01–F03), connect the agreed
supplement and declare dependencies (F04–F05). Resolve legacy configuration and
analysis contracts for suites included in the final scope. Do not lower numerical
thresholds. A clean source identity requires a separately authorized local
commit/worktree decision; none was made here.

## 7. Can we proceed directly to final validation?

Not as an authoritative release-acceptance campaign. The expensive FEM cases can
run, but the current final verdict is not sufficiently reliable. Fix the bounded
acceptance/workflow defects, then execute `RELEASE_VALIDATION_PLAN.md`. Additional
tutorials, broad experimental campaigns and scalable large-N SC are not required
before a honestly scoped v1.2 release.

## Audit execution and deliverables

- 251 Python tests passed in 33.94 s; eight selected CTests passed in 2.85 s.
- 90 CTests discovered; 507 JSON documents inspected, including 497 simulation
  configs; three runtime dry runs accepted; seven CLI help interfaces checked.
- 34 retained historical summary/provenance documents inspected; 52 coverage rows.
- Full report: `VALIDATION_BENCH_AUDIT.md`; issues: `AUDIT_FINDINGS.md`; matrix:
  `VALIDATION_COVERAGE.csv`; commands/dependencies/acceptance: `RELEASE_VALIDATION_PLAN.md`.
- Diagnostic scripts and outputs remain under this audit directory. No full
  physical campaign, expensive performance run, source repair or reference
  regeneration was performed. No commits, pushes, branches, tags, releases or
  Git remote operations were made.
